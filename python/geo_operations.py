import geopandas as gpd
import numpy as np
import os, os.path
import pandas as pd
import shapefile as ps
import shapely
import shapely.geometry
import support_functions as sf
import time
import topojson as tp


class CommunityMap:

    def __init__(self, fp_shp_tessellation:str, fp_csv_alignment:str):

        self.fp_csv_alignment = fp_csv_alignment
        self.fp_shp_tessellation = fp_shp_tessellation

        self.field_template_community_id_base = "comm_id"
        self.field_template_community_id_output = f"{self.field_template_community_id_base}_%s"
        self.projection_crs =  "EPSG:4326"
        self.simplify_epsilon_deg = 0.001

        self.field_geoid = "GEOID"
        self.field_geoid_with_year = "GEOID20"

        self.tessellation = self.get_tessellation()
        self.community_membership = self.get_community_membership()


        
    def get_tessellation(self, 
        fp_shp_tessellation:str = None
    ) -> gpd.GeoDataFrame:
        """
        Load a geopandas with the tessellation for dissolution
        
        Function Arguments
        ------------------
        fp_shp_tessellation: file path for shapefile with tesselation
        """
        # get default and check path
        fp_shp_tessellation = self.fp_shp_tessellation if (fp_shp_tessellation is None) else fp_shp_tessellation
        sf.check_path(fp_shp_tessellation, False)

        # read the geo dataframe and reproject if necessary (or assign projection)
        gdf_return = gpd.read_file(fp_shp_tessellation)
        if gdf_return.crs is not None:
            gdf_return.to_crs(self.projection_crs)
        else:
            gdf_return.crs = self.projection_crs

        # additional cleaning
        gdf_return[self.field_geoid_with_year] = gdf_return[self.field_geoid_with_year].astype(str)

        return gdf_return



    def get_community_membership(self, 
        fp_csv_alignment:str = None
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
