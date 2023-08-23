import geopandas as gpd
import logging
import numpy as np
import os, os.path
import pandas as pd
import pyproj
import geopandas as gpd
import re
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
    - alignment_table: community alignment table, indexed by self.key_geo,
        mapping tessellation tiles to community membership
    - tessellation: path to shp file containing the tessellation or a
        GeoDataFrame containing the tessellation
    - tessellation_census_scale: resolution of the tessellation from Census. If
        None, no cleaning of key values is performed. Otherwise, GEOID values
        are stored as strings according to FIPS code width

    Keyword Arguments
    -----------------
    - key_geo_alignment: geo key to use across tables
    - projection_crs: output coordinate reference system (CRS) specification
        string. Accepts the following inputs:
            * EPSG code
            * Proj4 string
    - regex_community_fields: regular expression defining matches for different
        community ids specified in alignment_table. Used to define community
        ids (capture groups) in `self.dict_community_field_to_id`
        If None, defaults to
            * re.compile(f"COMMUNITY_(\d*$)")
    - regex_key_geo: regular expression defining matches for varying geo keys.
        If None, defaults to
            * re.compile(f"{key_geo}(\d*$)")
    - simplify_epsilon_deg: simplification degree used in topojson.simplify to
        dissolve communities. Higher values indicate more simplification.
    - store_tessellation: store the tessellation, or use only to develop
        dissolved communities?
    """
    def __init__(self,
        alignment_table: Union[str, pd.DataFrame],
        tessellation: Union[str, gpd.GeoDataFrame],
        tessellation_census_scale: Union[str, None],
        key_geo_alignment: str = "GEOID",
        logger: Union[logging.Logger, None] = None,
        projection_crs: str = "EPSG:4326",
        regex_community_fields: str = re.compile("COMMUNITY_(\d*$)"),
        regex_key_geo: Union[re.Pattern, None] = None,
        simplify_epsilon_deg: float = 0.01,
        store_tessellation: bool = True
    ):

        self.logger = logger

        self._initialize_community_polygons()
        self._initialize_geo_properties(
            projection_crs,
            simplify_epsilon_deg
        )
        self._initialize_keys_geo(
            key_geo_alignment,
            regex_key_geo
        )
        self._initialize_tessellation(
            tessellation,
            tessellation_census_scale,
            store_tessellation
        )
        self._initialize_community_membership(
            alignment_table,
            regex_community_fields
        )





    ##################################
    #    INITIALIZATION FUNCTIONS    #
    ##################################

    def _initialize_community_membership(self,
        alignment_table: Union[str, None],
        regex_community_fields: Union[re.Pattern, None]
    ) -> pd.DataFrame:
        """
        Load community assignment table for elements of the tessellation. Sets
            the following properties:

            * self.all_community_fields
            * self.all_community_ids
            * self.community_alignment
            * self.dict_community_field_to_id (dictionary that matches each
                identified community id field to the id [capture group in
                regex])
            * self.dict_community_id_to_field
            * self.fp_alignment_table
            * self.regex_community_fields

        Optional Arguments
        ------------------
        - alignment_table: file path to community assignment CSV or data frame
            containing the table. Must include self.key_geo
        - regex_match_community_fields: regular expression used to match
            community id fields.
        """
        # get default and check path
        self.all_community_fields = None
        self.all_community_ids = None
        self.community_alignment = None
        self.dict_community_field_to_id = None
        self.dict_community_id_to_field = None
        self.fp_alignment_table = None
        self.regex_community_fields = None

        if isinstance(alignment_table, str):
            alignment_table = sf.check_path(alignment_table, False, throw_error_q = False)
            df_alignment = pd.read_csv(alignment_table) if (alignment_table is not None) else alignment_table
            self.fp_alignment_table = alignment_table

        elif isinstance(alignment_table,pd.DataFrame):
            df_alignment = alignment_table

        if df_alignment is not None:

            ##  GET GEO KEY

            key_geo = [x for x in df_alignment.columns if self.regex_key_geo.match(x) is not None]
            if len(key_geo) == 0:
                msg = f"Fatal Error: no valid geo keys found in community alignment DataFrame."
                self._log(msg, type_log = "error")
                raise RuntimeError(msg)
            #
            key_geo = key_geo[0]
            df_alignment.rename(
                columns = {key_geo: self.key_geo},
                inplace = True
            )


            ##  GET COMMUNITY COLUMNS

            fields_comm = [regex_community_fields.match(x) for x in df_alignment.columns if (regex_community_fields.match(x) is not None)]
            ids_comm = [x.groups()[0] for x in fields_comm]
            ids_comm = [(int(x) if str(x).isnumeric() else str(x)) for x in ids_comm]
            fields_comm = [x.string for x in fields_comm]


            ##  ADDITIONAL CLEANING

            width = self.dict_census_fips_widths.get(self.tessellation_census_scale)
            df_alignment[self.key_geo] = df_alignment[self.key_geo].apply(
                sf.clean_geo_key,
                field_width = width
            )

            self.all_community_fields = sorted(fields_comm)
            self.all_community_ids = sorted(ids_comm)
            self.community_alignment = df_alignment
            self.dict_community_field_to_id = dict(zip(fields_comm, ids_comm))
            self.dict_community_id_to_field = dict(zip(ids_comm, fields_comm))



    def _initialize_community_polygons(self,
    ) -> None:
        """
        Initialize some properties used to track community polygons that have
            been dissolved. Sets the following properties:

            * self.dict_community_polygons

        The dictionary `self.dict_community_polygons` maps community ids (which
            are found in self.all_community_ids) to GeoDataFrames of community
            polygons *only for communities that have been dissolved using
            self.combine_and_dissolve_communities*. This prevents redundant
            calls to self.combine_and_dissolve_communities, which can be time-
            intensive.
        """

        self.dict_community_polygons = {}



    def _initialize_geo_properties(self,
        projection_crs: str,
        simplify_epsilon_deg: float,
        default_crs: str = "EPSG:4326"
    ) -> pd.DataFrame:
        """
        Initialize some properties for output geometries, including the
            coordinate reference system (CRS) and the simplification degree for
            topological simplication. Sets the following properties:

            * self.crs (pyproj.crs object)
            * self.crs_string (string denoting the crs)
            * self.dict_census_fips_widths
            * self.simplify_epsilon_deg

        Function Arguments
        ------------------
        - projection_crs: output coordinate reference system specified. Accespts

            * EPSG code
            * Proj4 string

        - simplify_epsilon_deg: simplification degree used in topojson.simplify to
            dissolve communities. Higher values indicate more simplification.

        Keyword Arguments
        -----------------
        - default_crs: default CRS to use if invalid CRS is specified.
        """

        ##  CHECK COORDINATE REFERENCE SYSTEM

        crs_string = default_crs
        try:
            crs = pyproj.crs.CRS(projection_crs)
            crs_string = projection_crs
        except Exception as e:
            self._log(
                f"Error trying to set out projection CRS '{projection_crs}': {e}.\tDefaulting to {crs}.",
                type_log = "error"
            )
            crs = pyproj.crs.CRS(crs_string)

        self.crs = crs
        self.crs_string = crs_string


        ##  CHECK TOPOLOGICAL SIMPLIFICATION DEGREE

        self.simplify_epsilon_deg = (
            min(max(simplify_epsilon_deg, 0), 1)
            if (isinstance(simplify_epsilon_deg, float) or isinstance(simplify_epsilon_deg, int))
            else None
        )


        ##  OTHER BASIC INITIALIZATIONS

        self.dict_census_fips_widths = {
            "block": 15,
            "block_group": 12,
            "tract": 11
        }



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

        regex_key_geo = re.compile(f"{key_geo}(\d*$)") if not isinstance(regex_key_geo, re.Pattern) else regex_key_geo

        self.key_geo = key_geo
        self.regex_key_geo = regex_key_geo



    def _initialize_tessellation(self,
        tessellation: Union[str, gpd.GeoDataFrame],
        tessellation_census_scale: Union[str, None],
        store_tessellation: bool
    ) -> None:
        """
        Load a geopandas with the tessellation for dissolution. Sets the
            following properties:

            * self.fp_shp_tessellation
            * self.key_geo_fixed_width
            * self.store_tessellation
            * self.tessellation
            * self.tessellation_census_scale

        Function Arguments
        ------------------
        - tessellation: file path for shapefile with tessellation OR GeoDataFrame
            defining the tessellation
        - tessellation_census_scale: optional specification of census scale;
            specificying a string value here (either "block", "block_group",
            "tract") will ensure that geo keys are properly stored in data
            tables. If None, geo keys are stored as strings.
        - store_tessellation: store the tessellation? Used to set
            self.tessellation on initialization

        Keyword Arguments
        -----------------
        - field_input_key_geo: field in tessellation containing the geo key.
            This field is renamed to self.key_geo
        """

        # get tessellation based on file path or geodataframe
        gdf_return = None
        self.fp_shp_tessellation = None
        self.key_geo_fixed_width = None
        self.tessellation = None
        self.tessellation_census_scale = None
        self.store_tessellation = bool(store_tessellation)

        if isinstance(tessellation, str):
            tessellation = sf.check_path(tessellation, False, throw_error_q = False)
            gdf_return = gpd.read_file(tessellation) if (store_tessellation and (tessellation is not None)) else gdf_return
            self.fp_shp_tessellation = tessellation

        elif isinstance(tessellation, gpd.GeoDataFrame):
            gdf_return = tessellation if store_tessellation else gdf_return


        if gdf_return is not None:

            # set tesellation census scale
            self.key_geo_fixed_width = self.dict_census_fips_widths.get(tessellation_census_scale)
            self.tessellation_census_scale = tessellation_census_scale if (
                self.key_geo_fixed_width is not None
            ) else None

            try:
                gdf_return = self.prepare_tessellation(gdf_return)
                self._log(f"Successfully initialized tessellation.", type_log = "info")

            except Exception as e:
                self._log(f"Error initialization tessellation: {e}", type_log = "error")
                self.key_geo_fixed_width = None
                self.tessellation_census_scale = None
                gdf_return = None

            self.tessellation = gdf_return




    ###########################
    #    UTILITY FUNCTIONS    #
    ###########################

    def _log(self,
        msg: str,
        type_log: str = "log",
        **kwargs
    ) -> None:
        """
        Clean implementation of sf._optional_log in-line using default logger. See
            ?sf._optional_log for more information.

        Function Arguments
        ------------------
        - msg: message to log

        Keyword Arguments
        -----------------
        - type_log: type of log to use
        - **kwargs: passed as logging.Logger.METHOD(msg, **kwargs)
        """
        sf._optional_log(self.logger, msg, type_log = type_log, **kwargs)



    def prepare_tessellation(self,
        tessellation: gpd.GeoDataFrame
    ) -> gpd.GeoDataFrame:
        """
        Prepare a tessellation for use/integration with community map. Called
            on initialization of self.tessellation if store_tessellation = True.
            Otherwise, called when combining and dissolving.
        """

        # read the geo dataframe and reproject if necessary (or assign projection)
        if tessellation.crs is not None:
            tessellation.to_crs(self.crs_string)
        else:
            tessellation.crs = self.crs_string

        # find geo key
        key_geo = [x for x in tessellation.columns if self.regex_key_geo.match(x) is not None]
        if len(key_geo) == 0:
            msg = f"Fatal Error in prepare_tessellation: no valid geo keys found in tessellation GeoDataFrame."
            self._log(msg, type_log = "error")
            raise RuntimeError(msg)

        key_geo = key_geo[0]
        tessellation.rename(
            columns = {key_geo: self.key_geo},
            inplace = True
        )

        # additional cleaning
        tessellation[self.key_geo] = tessellation[self.key_geo].apply(
            sf.clean_geo_key,
            field_width = self.key_geo_fixed_width
        )

        return tessellation






    ###########################
    #    CORE FUNTIONALITY    #
    ###########################

    ##  convert a community to a shapefile and retrieve a node attribute
    def combine_and_dissolve_communities(self,
        tessellation: Union[gpd.GeoDataFrame, None] = None,
        check_tessellation: bool = True,
        community_id: Union[int, str, None] = None,
        field_geometry: str = "geometry",
        field_num_tiles: str = "num_tiles",
        function_aggregate: str = "sum",
        overwrite_if_exists_q: bool = False,
        prequantize_q: bool = False,
        topology_simplification_degree: Union[float, None] = None,
    ) -> tuple:
        """
        Convert a community to a shapefile and retrieve a node attribute

        Operational Note
        ----------------
        Community polygons that are generated using
            combine_and_dissolve_communities are stored in
            self.dict_community_polygons, indexed by the community_id, once
            they've been generated. If the community_id that is specified
            already exists in self.dict_community_polygons, the
            combine_and_dissolve_communities() method will return that
            GeoDataFrame to reduce computational redundancy. To overwrite an
            existing set of community polygons associated with id community_id,
            set overwrite_if_exists_q = True.

        Optional Arguments
        ------------------
        - tessellation: tessellation to use for combining and dissolving. If no
            tessellation is stored as self.tessellation, must specify one
            exogenously. If None and self.tessellation is None, returns None.

        Keyword Arguments
        -----------------
        - check_tessellation: check the input tessellation? Only called if
            self.tessellation is None
        - community_id: community id to run. Must be a member of
            self.all_community_ids. If None, defaults to first element of
            self.all_community_ids (in cases where only one community id is
            specified, runs that id)
        - field_geometry: Geopandas field storing geometry in tessellation
        - field_num_tiles: internal field used for aggregation and storing the
            number of tiles within a community
        - function_aggregate: function to use to aggregate data fields when
            dissolving polygons. Only applies to count.
        - overwrite_if_exists_q: community polygons that are generated using
            combine_and_dissolve_communities are stored in
            self.dict_community_polygons. To overwrite an existing set with
            the specified community_id, set `overwrite_if_exists_q = True`
        - prequantize_q: prequantize topology before simplification? default is
            False. Information on this process can be found at
            https://stackoverflow.com/questions/18900022/topojson-quantization-vs-simplification
        - topology_simplification_degree: used in topojson.toposimplify
        """

        ##  SOME TRIVIAL RETURNS

        # check if the community already exists
        gdf_return = self.dict_community_polygons.get(community_id)
        if (gdf_return is not None) and not overwrite_if_exists_q:
            return gdf_return

        # return None if no tessellation is available

        crs_string = self.crs_string
        if not isinstance(tessellation, gpd.GeoDataFrame):
            if (self.tessellation is None):
                return None
            else:
                tessellation = self.tessellation
        elif check_tessellation:
            tessellation = self.prepare_tessellation(tessellation)
        else:
            crs_string = tessellation.crs


        # check specifications and initialize some key components
        topology_simplification_degree = self.simplify_epsilon_deg if (topology_simplification_degree is None) else topology_simplification_degree
        community_id = community_id if (community_id is not None) else self.all_community_ids[0]
        field_comm_i = self.dict_community_id_to_field.get(community_id)

        # return None if invalid specification
        if field_comm_i is None:
            return None


        ##  BUILD COMMUNITIES IF NEEDED

        # merge community alignment to tessellation, then dissolve
        df_combine_communities = pd.merge(
            tessellation,
            self.community_alignment[[self.key_geo, field_comm_i]],
            how = "inner",
            on = [self.key_geo],
        ).reset_index(
            drop = True
        )

        # after building attribute table, add a count field (num_blocks) and set coordinates
        df_combine_communities = df_combine_communities[
            [field_comm_i, field_geometry]
        ]
        df_combine_communities[field_num_tiles] = np.ones(len(df_combine_communities))
        df_combine_communities = gpd.GeoDataFrame(df_combine_communities)
        df_combine_communities.crs = crs_string

        # dissolve shapes
        df_combine_communities = df_combine_communities[
            ~df_combine_communities[field_geometry].isna()
        ]
        df_combine_communities = df_combine_communities.dissolve(
            by = field_comm_i,
            aggfunc = function_aggregate
        ).reset_index()

        # simplify geometry
        ta_0 = time.time()
        if topology_simplification_degree is not None:
            self._log(f"Simplifying polygons for community {community_id}...", type_log = "info")

            df_combine_communities = tp.Topology(
                df_combine_communities,
                prequantize = prequantize_q
            )
            df_combine_communities = df_combine_communities.toposimplify(
                topology_simplification_degree
            ).to_gdf()

        df_combine_communities.crs = crs_string
        df_combine_communities.to_crs(self.crs_string) if (crs_string != self.crs_string) else None

        # notify
        ta_1 = round(time.time() - ta_0, 1)
        self._log(f"Simplification of {community_id} polygons complete in {ta_1} seconds.", type_log = "into")

        # update internal dictionary
        self.dict_community_polygons.update({community_id: df_combine_communities})

        return df_combine_communities
