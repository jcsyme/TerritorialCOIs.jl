import geopandas as gpd
import numpy as np
import os, os.path
import pandas as pd
import geopandas as gpd
import shapefile as ps
import shapely
import shapely.geometry
import support_functions as sf
import time
import topojson as tp
from typing import *


class CommunityMap:
    
    """
    Define a map based on a community alignment table and the 
        tessellation shapefile.
        
    Initialization Arguments
    ------------------------
    - tessellation: path to shp file containing the tessellation
        or a GeoDataFrame containing the tessellation
    
    Keyword Arguments
    -----------------
    - key_geo_alignment: geo key to use across tables
    - regex_key_geo: regular expression defining matches for varying
        geo keys. If None, defaults to 
        
        fkey_geo_alignment_"
    - store_tessellation: store the tessellation, or use only to 
        develop dissolved communities?
    """
    def __init__(self, 
        tessellation: Union[str, gpd.GeoDataFrame], 
        alignment_table: Union[str, pd.DataFrame],
        key_geo_alignment: str = "GEOID",
        regex_key_geo: Union[re.Pattern, None] = None,
        store_tessellation: bool = True
    ):

        self.field_template_community_id_base = "comm_id"
        self.field_template_community_id_output = f"{self.field_template_community_id_base}_%s"
        self.projection_crs =  "EPSG:4326"
        self.simplify_epsilon_deg = 0.001
        
        self._initialize_keys_geo()

        self.field_geoid = "GEOID"
        self.field_geoid_with_year = "GEOID20"

        self.tessellation = self._initialize_tessellation(tessellation)
        self.community_membership = self._initialize_community_membership(alignment_table)
    
    
    

        
    def get_tessellation(self, 
        tessellation: Union[str, gpd.GeoDataFrame],
        s: Union[str, None] = None
    ) -> gpd.GeoDataFrame:
        """
        Load a geopandas with the tessellation for dissolution. Sets the
            following properties:
            
            * self.fp_shp_tessellation
        
        Function Arguments
        ------------------
        tessellation: file path for shapefile with tesselation OR GeoDataFrame
            defining the tessellation
            
        Keyword Arguments
        -----------------
        - field_input_key_geo: field in tessellation containing the geo key.
            Is renamed to self.key_geo
        """
        
        # get tessellation based on file path or geodataframe
        if isinstance(tessellation, str):
            sf.check_path(tessellation, False)
            gdf_return = gpd.read_file(fp_shp_tessellation)
            self.fp_shp_tessellation = tessellation
            
        elif isinstance(tessellation, gpd.GeoDataFrame):
            gdf_return = tessellation
            self.fp_shp_tessellation = None
            
    
        # read the geo dataframe and reproject if necessary (or assign projection)
        if gdf_return.crs is not None:
            gdf_return.to_crs(self.projection_crs)
        else:
            gdf_return.crs = self.projection_crs

        # additional cleaning
        gdf_return[self.field_geoid_with_year] = gdf_return[self.field_geoid_with_year].astype(str)

        return gdf_return



    def _initialize_community_membership(self, 
        fp_csv_alignment: Union[str, None] = None
    ) -> pd.DataFrame:
        """
        Load community assignment table for elements of the tessellation
        
        Function Arguments
        ------------------
        fp_shp_tessellation: file path to community assignment CSV
        """
        # get default and check path
        fp_csv_alignment = self.fp_csv_alignment if (fp_csv_alignment is None) else fp_csv_alignment
        sf.check_path(fp_csv_alignment, False)

        # read and prepare the input data frame
        df_return = pd.read_csv(fp_csv_alignment, dtype = {self.field_geoid: str})
        df_return.rename(columns = {self.field_geoid: self.field_geoid_with_year}, inplace = True)

        return df_return
    
    
    
    def _initialize_keys_geo(self,
        key_geo: str,
        regex_key_geo: Union[re.Pattern, None]
    ) -> re.Pattern:
        """
        Initialize geo keys for the Community Map. Sets the following
            properties:
            
            * self.key_geo
            * self.regex_key_geo
            
        Function Arguments
        ------------------
        key_geo: key used to specify unique polygon entries in the
            tessellation and other associated tables
            
        Keyword Arguments
        -----------------
        - regex_key_geo: optional regular expression used to define
            potential matches
        """
        
        regex_key_geo = re.compile(f"{key_geo}(.?\d*$)") if not isinstance(regex_key_geo, re.Pattern) else regex_key_geo
        
        self.regex_key_geo = regex_key_geo




    ##  convert a community to a shapefile and retrieve a node attribute
    def combine_and_dissolve_communities(
        self,
        community_id: int,
        topology_simplification_degree: float = None,
        prequantize_q: bool = False
    ) -> tuple:
        """
        Convert a community to a shapefile and retrieve a node attribute

        Function Arguments
        ------------------
        community_id:

        comm_obj: a cluster object produced by igraph
        vec_vertices_ordered: a numpy array (int) of vertices ordered by node_id
        df_node_id: a node id data frame (df_attribute_node_id_geo)
        field_comm_new: string specifying the new field to use in output dataframes (e.g., community_id_1)
        return_shapes_q: return geopandas data frame of communities? if False, no geodataframe will be calculated. Default is True.
        topology_simplification_degree: used in topojson.toposimplify
        prequantize_q: prequantize topology before simplification? default is False. Information on this process can be found at https://stackoverflow.com/questions/18900022/topojson-quantization-vs-simplification
        """

        topology_simplification_degree = self.simplify_epsilon_deg if (topology_simplification_degree is None) else topology_simplification_degree

        field_comm_i = self.field_template_community_id_output%(community_id)
        # merge in geometry before dissolving
        df_combine_communities = pd.merge(
            self.tessellation,
            self.community_membership[[self.field_geoid_with_year, field_comm_i]],
            how = "inner",
            on = [self.field_geoid_with_year],
        ).rename(
            columns = {field_comm_i: self.field_template_community_id_base}
        ).reset_index(
            drop = True
        )

        # after building attribute table, add a count field (num_blocks) and set coordinates
        df_combine_communities = df_combine_communities[
            [self.field_template_community_id_base, "geometry"]
        ]
        df_combine_communities["num_blocks"] = np.ones(len(df_combine_communities))
        df_combine_communities = gpd.GeoDataFrame(df_combine_communities)
        df_combine_communities.crs = self.projection_crs

        # dissolve shapes
        df_combine_communities = df_combine_communities[~df_combine_communities["geometry"].isna()]
        df_combine_communities = df_combine_communities.dissolve(by = self.field_template_community_id_base, aggfunc = "sum").reset_index()

        # simplify geometry
        ta_0 = time.time()
        print("Simplifying polygons...")
        df_combine_communities = tp.Topology(df_combine_communities, prequantize = prequantize_q)
        df_combine_communities = df_combine_communities.toposimplify(topology_simplification_degree).to_gdf()
        df_combine_communities.crs = self.projection_crs
        print(f"Simplification complete in {round(time.time() - ta_0, 1)} seconds.")


        return df_combine_communities
