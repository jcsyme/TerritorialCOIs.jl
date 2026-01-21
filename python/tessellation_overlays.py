import argparse
import geo_operations as go
import geopandas as gpd
import logging
import numpy as np
import os, os.path
import pandas as pd
import pyproj
import setup_analysis as sa
import shapefile as ps
import support_functions as sf
import time
import warnings
from typing import Union



##########################
#    GLOBAL VARIABLES    #
##########################

# crs
_CRS_MOLLWEIDE =  "ESRI:54009"
_CRS_WGS_84 = "EPSG:4326"

# fields
_FIELD_AREA_MOLLWEIDE = "AREA_MOLLWEIDE"
_FIELD_GEOMETRY = "geometry"



###################
#    FUNCTIONS    #
###################

##  add area to geodataframe using specified projection
def add_area(
    gdf: gpd.GeoDataFrame,
    # Mollweide: https://epsg.io/54009
    crs_area: str = _CRS_MOLLWEIDE,
    field_area: str = _FIELD_AREA_MOLLWEIDE,
    field_geometry: str = _FIELD_GEOMETRY,
) -> gpd.GeoDataFrame:
    """
        Add an area of each geometry to the GeoDataFrame.

        Function Arguments
        ------------------
        - gdf: GeoDataFrame to add areas to

        Keyword Arguments
        -----------------
        - crs_area: equal area projection used to calculate polygon area. Default is Mollweide: https://epsg.io/54009
        - field_area: field to add to the dataframe (default _FIELD_AREA_MOLLWEIDE)
        - field_geometry: field containing geometry
    """

    # communities
    gdf_copy = gdf[[field_geometry]].to_crs(crs_area)
    gdf[field_area] = gdf_copy[field_geometry].area
    del gdf_copy

    return gdf



##  add bounding boxes
def add_bounds(
    gdf: gpd.GeoDataFrame
) -> gpd.GeoDataFrame:
    """
        Add geometry bounds to GeoDataFrame gdf
    """
    # CRS to pass
    crs_pass = gdf.crs
    gdf = gpd.GeoDataFrame(
        pd.concat([
            gdf,
            gdf.bounds
            ],
            axis = 1
        )
    )
    # update CRS
    gdf.crs = crs_pass

    return gdf



##  check geo file paths
def check_file_geo(
    path: str
) -> str:

    exts_valid = ["shp", "geojson"]
    fp = sf.check_path(path, throw_error_q = False)

    if (fp is None):
        log.info(f"Error: path '{path}' not found.")
        return -1

    elif not any([fp.endswith(f".{x}") for x in exts_valid]):
        str_valid = ", ".join([f"'.{x}'" for x in exts_valid])
        log.info(f"Error: invalid geospatial data file specification '{path}' -- valid extensions are {str_valid}.")
        return -1

    return fp



##  check output file
def check_file_output(
    path: str,
    include_shp: bool
) -> str:

    # check output directory
    dir_out = sf.check_path(os.path.dirname(path), create_q = True)
    fn_out = os.path.basename(path)

    # check output file name specification
    if not fn_out.endswith(".csv"):
        fn_out = ".".join(fn_out.split(".")[0:-1] + ["csv"]) if ("." in fn_out) else f"{fn_out}.csv"
        fp_out = os.path.join(dir_out, fn_out)
    else:
        fp_out = path

    # create areas output path
    fp_out_areas = os.path.join(dir_out, fn_out.replace(".csv", "_tessellation_areas.csv"))
    # create geo path if necessary
    fp_out_geo = os.path.join(dir_out, fn_out.replace(".csv", ".shp")) if include_shp else None

    return fp_out, fp_out_areas, fp_out_geo



##  filter tessellations to only those that have bounding boxes that overlap the target bounding box
def filter_tessellation_and_overlay(
    gdf_tessellation: gpd.GeoDataFrame,
    gdf_polygon_target: gpd.GeoDataFrame,
    field_area_tessellation: str,
    fields_id_polygon_target: list,
    crs_area_calculation: str = _CRS_MOLLWEIDE,
    crs_target: str = _CRS_WGS_84,
    field_area_overlay: str = "AREA_MOLLWEIDE_OVERLAY",
    field_geometry: str = _FIELD_GEOMETRY
) -> gpd.GeoDataFrame:

    """
        Filter a tessellation using a bounding box around gdf_polygon_target, then overlay tessellation tiles within the bounding against target polygon. Returns a GeoDataFrame of tessellation components with fractional areas that overlay the target polygon.

        Function Arguments
        ------------------
        - gdf_tessellation: GeoDataFrame including polygons for tessellation
        - gdf_polygon_target: polygon to evaluate as target (for Expected Split Index or Uncertainty Bits)
            * Note: if more than one row is passed, will only take first row.
        - field_area_tessellation: field specifying the area of each tile in the tessellation. Used to calculate the fraction of each tile within the target polygon.
        - fields_id_polygon_target: ID fields in the target polygon

        Keyword Arguments
        -----------------
        - crs_area_calculation: CRS used to calculate areas
        - crs_target: output CRS for GeoDataFrame
        - field_area_overlay: field used for output area of overlay (polygon target)
        - field_geometry: geometry field (shared by each geo data frame)
    """

    ##  Checks and basic initialization

    gdf_polygon_target = gdf_polygon_target.iloc[0:1] if len(gdf_polygon_target) >= 1 else None
    if gdf_polygon_target is None:
         return None
    # setup some fields
    field_max_x = "maxx"
    field_max_y = "maxy"
    field_min_x = "minx"
    field_min_y = "miny"
    # check presence of required fields
    sf.check_fields(gdf_tessellation, [field_max_x, field_max_y, field_min_x, field_min_y, field_geometry])
    sf.check_fields(gdf_polygon_target, [field_max_x, field_max_y, field_min_x, field_min_y, field_geometry] + fields_id_polygon_target)
    # get bounds for target
    target_max_x = float(gdf_polygon_target[field_max_x].iloc[0])
    target_max_y = float(gdf_polygon_target[field_max_y].iloc[0])
    target_min_x = float(gdf_polygon_target[field_min_x].iloc[0])
    target_min_y = float(gdf_polygon_target[field_min_y].iloc[0])


    ##  Filter using bounding boxes and prepare for overlay

    crs_pass = gdf_tessellation.crs
    gdf_filt = gdf_tessellation[
        (gdf_tessellation[field_min_x] <= target_max_x) &
        (gdf_tessellation[field_max_x] >= target_min_x) &
        (gdf_tessellation[field_min_y] <= target_max_y) &
        (gdf_tessellation[field_max_y] >= target_min_y)
    ].reset_index(drop = True)
    # convert to GeoDataFrame and set CRS
    gdf_filt = gpd.GeoDataFrame(gdf_filt)
    gdf_filt.crs = crs_pass
    # reproject to shared CRS and do overlay
    gdf_filt = gdf_filt.to_crs(crs_target)
    gdf_target = gdf_polygon_target[fields_id_polygon_target + [field_geometry]].to_crs(crs_target)


    ##  Generate the overlay, add areas, and calculate the fraction of each tiles' area that intersects the target polygon

    gdf_overlay = gpd.overlay(
        gdf_target,
        gdf_filt,
        how = "intersection"
    )
    # add areas
    gdf_overlay = add_area(
        gdf_overlay,
        crs_area = crs_area_calculation,
        field_geometry = field_geometry,
        field_area = field_area_overlay
    )
    # add fraction of component area
    field_frac = f"FRAC_TESSELLATION"
    gdf_overlay[field_frac] = np.array(gdf_overlay[field_area_overlay])/np.array(gdf_overlay[field_area_tessellation])


    return gdf_overlay



##  wrapper for filter_tessellation_and_overlay that prepares input GeoDataFrame and output GeoDataFrame
def get_tessellation_overlay(
    gdf_tessellation: gpd.GeoDataFrame,
    gdf_target: gpd.GeoDataFrame,
    field_area_base: str,
    field_area_tessellation: str,
    fields_id_polygon_target: list,
    fields_id_tessellation: list,
    field_geometry: str = _FIELD_GEOMETRY,
    field_max_x: str = "maxx",
    field_max_y: str = "maxy",
    field_min_x: str = "minx",
    field_min_y: str = "miny",
    **kwargs
):
    """
        Function Arguments
        ------------------
        - gdf_tessellation: GeoDataFrame including polygons for tessellation
        - gdf_target: polygon to evaluate as target (for Expected Split Index or Uncertainty Bits)
            * Note: if more than one row is passed, will only take first row.
        - field_area_base: field area in gdf_tessellation containing area.
        - field_area_tessellation: field specifying the area of each tile in the tessellation. Renamed and used to calculate the fraction of each tile within the target polygon.
        - fields_id_polygon_target: ID fields in the target polygon
        - fields_id_tessellation: ID fields in the tessellation

        Keyword Arguments
        -----------------
        - field_geometry: field in GeoDataFrames that stores geometry
        - field_max_x: field giving bounding box max x (longitude)
        - field_max_y: field giving bounding box max y (latitude)
        - field_min_x: field giving bounding box min x (longitude)
        - field_min_y: field giving bounding box min y (latitude)
        - **kwargs: passed to filter_tessellation_and_overlay()
    """

    fields_ext_tessellation = fields_id_tessellation + [
        field_max_x,
        field_max_y,
        field_min_x,
        field_min_y,
        field_area_base,
        field_geometry
    ]
    # check fields
    keep_going_q = sf.check_fields(gdf_tessellation, fields_ext_tessellation, throw_error_q = False)
    if not keep_going_q:
        return None

    gdf_tessellation_filter = gdf_tessellation[fields_ext_tessellation].rename(
        columns = {
            field_area_base: field_area_tessellation
        }
    )
    gdf_overlay = filter_tessellation_and_overlay(
        gdf_tessellation_filter,
        gdf_target,
        field_area_tessellation,
        fields_id_polygon_target
    )

    gdf_overlay.drop(
        [
            field_area_tessellation,
            field_max_x,
            field_max_y,
            field_min_x,
            field_min_y
        ],
        axis = 1,
        inplace = True
    )

    return gdf_overlay



##   collect arguments from command land
def parse_arguments() -> dict:

    parser = argparse.ArgumentParser(
        description = "Overlay target features against a tessellation and, for each feature, generate the fraction of each tessellation element associated with that feature (no feature implies 0 overlap)."
    )

    parser.add_argument(
    	"--field-key-targets",
        type = str,
        help = "Field containing the key for target polygons in geographic dataset specified in --path-targets",
        required = True
    )

    parser.add_argument(
    	"--field-key-tessellation",
        type = str,
        help = "REQUIRED. Field containing the key for tessellation polygons in geographic dataset specified in --path-tessellation",
        required = True
    )

    parser.add_argument(
    	"--path-tessellation",
        type = str,
        help = "Path to tessellation geo data (.shp, .geojson)",
        required = True
    )

    parser.add_argument(
    	"--path-targets",
        type = str,
        help = "Path to overlay target geo data (.shp, .geojson)",
        required = True
    )

    parser.add_argument(
    	"--path-output",
        type = str,
        help = "Path to output data table (.csv). If flag --save-polygons is included, will save output overlay geodata using this path and replace the .csv extension with .shp."
    )

    parser.add_argument(
    	"--projection-area",
        type = str,
        help = f"Projection CRS to use for calculating areas in comparison. Default is Mollweide ({_CRS_MOLLWEIDE})",
        default = _CRS_MOLLWEIDE,
    )

    parser.add_argument(
    	"--save-polygons",
        help = "If present, will save overlay polygons to a shapefile with the same name as --path-output (using .shp extension)",
        action = "store_true"
    )

    parsed_args = parser.parse_args()

    """
    # Since defaults are env vars, still need to checking to make sure its passed
    errors = []

    if parsed_args.region is None:
        errors.append("Missing --region or SNOWFLAKE_REGION")

    if parsed_args.role is None:
        errors.append("Missing --role or SNOWFLAKE_ROLE")

    if parsed_args.warehouse is None:
        errors.append("Missing --warehouse or SNOWFLAKE_WAREHOUSE")

    if parsed_args.schema is None:
        errors.append("Missing --schema or SNOWFLAKE_SCHEMA")

    if parsed_args.database is None:
        errors.append("Missing --database or SNOWFLAKE_DATABASE")

    if parsed_args.run_ids is None:
        errors.append("Missing --run-ids")

    if parsed_args.state is None:
        errors.append("Missing --state")

    if errors:
        raise ValueError(f"Missing arguments detected: {errors}")
    """

    # json args over-write specified args
    parsed_args_as_dict = vars(parsed_args)

    return parsed_args_as_dict



##  prepare a geodataframe for overlay and identification of fractions
def prep_gdf(
    gdf: gpd.GeoDataFrame,
    # Mollweide: https://epsg.io/54009
    crs_area: str = _CRS_MOLLWEIDE,
    field_area: str = _FIELD_AREA_MOLLWEIDE,
    field_geometry: str = _FIELD_GEOMETRY
) -> gpd.GeoDataFrame:

    """
        Prepare GeoDataFrame gdf

        Function Arguments
        ------------------
        - gdf: GeoDataFrame to add bounds + area to

        Keyword Arguments
        -----------------
        - crs_area: equal area projection used to calculate polygon area. Default is Mollweide: https://epsg.io/54009
        - field_area: field to add to the dataframe (default _FIELD_AREA_MOLLWEIDE)
        - field_geometry: field containing geometry
    """

    gdf = add_area(gdf)
    gdf = add_bounds(gdf)

    return gdf



#####################
#    BASIC CLASS    #
#####################

class area_projection:
    """
        Initialize an area projection from arguments. Valid projections include:

        - ESRI:54009 (Mollweide)
        - ESRI:54052 (Goode Homolosine Land)
    """
    def __init__(self,
        projection_string: str,
        logger: Union[None, logging.Logger] = None
    ):

        self.logger = logger

        (
            self.field_area_base,
            self.field_area_overlay,
            self.field_area_tessellation,
            self.projection_name,
            self.projection_string
        ) = self.get_proj_info(projection_string)


    def get_proj_info(self,
        projection_string: str,
        default: str = _CRS_MOLLWEIDE,
    ):
        # "ESRI:54009" = MOLLWEIDE
        # "ESRI:54052" = GOODE_HOMOLOSINE_LAND
        try:
            proj = pyproj.CRS.from_string(projection_string)
        except:
            proj = pyproj.CRS.from_string(default)
            if self.logger is not None:
                self.logger.info(f"Area projection '{projection_string}' not found. Setting to default '{default}'")

        projection_name = proj.name.replace("World_", "").replace(" ", "_").strip().upper()
        crs = projection_string

        # setup some fields
        field_area_base = f"AREA_{projection_name}"
        field_area_overlay = f"{field_area_base}_OVERLAY"
        field_area_tessellation = f"{field_area_base}_TESSELLATION"

        return field_area_base, field_area_overlay, field_area_tessellation, projection_name, projection_string


#
def setup_logger(namespace: str) -> None:

    global logger

    # configure
    logging.basicConfig(
        filename = sa.fp_logging_py,
        level = logging.DEBUG
    )
    logger = logging.getLogger(namespace)
    # create console handler and set level to debug
    ch = logging.StreamHandler()
    ch.setLevel(logging.DEBUG)
    # create formatter
    formatter = logging.Formatter('%(asctime)s - %(levelname)s - %(message)s')
    # add formatter to ch
    ch.setFormatter(formatter)
    # add ch to logger
    logger.addHandler(ch)

    return logger



#
def main(
    args: dict,
    log: Union[None, logging.Logger],
    use: str = "write_files"
) -> Union[None, gpd.GeoDataFrame, pd.DataFrame]:
    """
        Called to calcualte overlays of tessellations over target polygons. Generates tessellation features that overlay each target feature along with the fraction of the area of each intersecting tessellation tile that overlaps with a given target feature. The return value depends on the value of "use" (see description below).

        Function Arguments
        ------------------
        - args: dictionary containing configuration arguments
        - log: logging.Logger object used to store stdout. If None, creates an object.

        Keyword Arguments
        -----------------
        - use: acceptable types are "write_files" or "get_dataframe" or "get_geodataframe"
            * do_all: write files to output and return a Geopandas GeoDataFrame
            * get_dataframe: return a pandas DataFrame with no writing
            * get_geodataframe: return a GeoDataFrame with no writing
            * write_files (default): write files to output. Return None
    """

    args = parse_arguments()

    if log is None:
        log = setup_logger(__name__)

    # setup some initialization
    field_id_targets = args.get("field_key_targets")
    field_id_tessellation = args.get("field_key_tessellation")
    field_geometry = _FIELD_GEOMETRY
    save_polygons = bool(args.get("save_polygons"))
    # get projection_related fields
    proj = area_projection(args.get("projection_area"))
    field_area_base = proj.field_area_base
    field_area_overlay = proj.field_area_overlay
    field_area_tessellation = proj.field_area_tessellation
    # check file paths
    fp_targets = check_file_geo(args.get("path_targets"))
    fp_tessellation = check_file_geo(args.get("path_tessellation"))
    fp_out, fp_out_areas, fp_out_geo = check_file_output(args.get("path_output"), save_polygons)


    ##  LOAD AND FORMAT DATA

    log.info(f"Reading tessellation from {fp_tessellation}")
    gdf_tessellation = gpd.read_file(fp_tessellation)
    log.info(f"Reading targets from {fp_targets}")
    gdf_targets = gpd.read_file(fp_targets)

    # add bounds and areas
    log.info(f"Preparing tessellation data frame")
    gdf_tessellation = prep_gdf(gdf_tessellation)
    log.info(f"Preparing targets data frame")
    gdf_targets = prep_gdf(gdf_targets)


    ##  LOOP OVER TARGETS

    df_overlay_fractions = []
    t0 = time.time()

    # get fractions and membership by target polygon
    for i in range(len(gdf_targets)):
        gdf_app = get_tessellation_overlay(
            gdf_tessellation,
            gdf_targets.iloc[i:(i + 1)],
            field_area_base,
            field_area_tessellation,
            [field_id_targets],
            [field_id_tessellation]
        )
        df_overlay_fractions.append(gdf_app)

        if len(gdf_app) > 0:
            id_target = str(gdf_app[field_id_targets].iloc[0])
        else:
            id_target = "NO VALID OVERLAYS FOUND"

        t1_cur = time.time()
        t_elapse_cur = np.round(t1_cur - t0, 2)

        log.info(f"\tCommunity {field_id_targets} = '{id_target}' complete at {t_elapse_cur} seconds.\n")


    df_overlay_fractions = pd.concat(df_overlay_fractions, axis = 0).reset_index(drop = True)
    t1 = time.time()
    t_elapse = np.round(t1 - t0, 2)

    log.info(f"Community overlays done in {t_elapse} seconds.")


    ##  DO OUTPUT

    # determine return types
    write_q = use in ["do_all", "write_files"]
    return_df_q = use in ["get_dataframe"]
    return_gdf_q = use in ["do_all", "get_geodataframe"]

    # write output if called for
    if write_q:
        if save_polygons:
            log.info(f"Writing shapefile to {fp_out_geo}.")
            df_overlay_fractions.to_file(fp_out_geo)

        log.info(f"Writing output dataframe to {fp_out}.")
        pd.DataFrame(
            df_overlay_fractions.drop(field_geometry, axis = 1)
        ).to_csv(
            fp_out, index = None, encoding = "UTF-8"
        )

        log.info(f"Writing tessellation areas to {fp_out_areas}.")
        pd.DataFrame(
            gdf_tessellation[[field_id_tessellation, field_area_base]]
        ).to_csv(
            fp_out_areas, index = None, encoding = "UTF-8"
        )

    # return if required
    log.info(f"tessellation overlay of targets complete.")
    if return_df_q:
        df_overlays = pd.DataFrame(df_overlay_fractions.drop(field_geometry, axis = 1))
        df_tessellation_areas = pd.DataFrame(gdf_tessellation[[field_id_tessellation, field_area_base]])
        return df_overlays, df_tessellation_areas
    elif return_gdf_q:
        return df_overlay_fractions
    else:
        return None
