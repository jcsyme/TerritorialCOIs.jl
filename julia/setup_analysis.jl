
#########################
#    SET DIRECTORIES    #
#########################

# load required modules

# local modules
# using CensusGeoFunctions
# using COIDataStructures
# using SupportFunctions
# using iGraphCInterfaces


## high level directory structure
dir_proj = dirname(dirname(@__FILE__))
print("TEMP! need to build a config file for these paths.")

dir_data = check_path("/Users/usuario/Documents/Dissertation/computing/data", false)#check_path(joinpath(dirname(dir_proj), "data"), false)
dir_bin = joinpath(dir_proj, "bin")
dir_jl = joinpath(dir_proj, "julia")
dir_out = check_path(joinpath(dir_proj, "out"), true)
dir_out_img = check_path(joinpath(dir_out, "img"), true)
dir_py = joinpath(dir_proj, "python")
dir_ref = check_path(joinpath(dir_proj, "ref"), false)


#################################
#    CREATE SOME KEY OBJECTS    #
#################################

##  get configuration and do some data cleaning on the dictionary
fp_config_cois = check_path(joinpath(dir_proj, "coi_clustering.config"), false)
config = Configuration(fp_config_cois, [:coi_geo_level, :similarity_function, :state_abbreviation, :table_retrieval_mode, :year_acs, :year_census])

##  create the CensusStateGeoDataset object; start by retrieving FIPS table from CSV ro from SQL query
fp_csv_fips_by_state = check_path(joinpath(dir_ref, "fips_by_state.csv"), false)
if config.get("table_retrieval_mode") == "csv"
    query_fips_by_state = ""
elseif config.get("table_retrieval_mode") == "sql"
    field_state_fips = :STATE
    field_state_abv = :STUSAB
    field_state_name = :STATE_NAME
    # build query
    query_fips_by_state = "select $(field_state_fips), $(field_state_abv), $(field_state_name) from "
end
df_fips_by_state = get_table(config.get("table_retrieval_mode"), fp_csv_fips_by_state, query_fips_by_state)
attribute_geo_level = AttributeTable(joinpath(dir_ref, "attribute_geo_level.csv"), :geo_level, [:fips_code_length])
geo_dataset = CensusStateGeoDataset(
    config.get("state_abbreviation"),
    config.get("year_census"),
    config.get("coi_geo_level"),
    df_fips_by_state,
    attribute_geo_level
)


##  setup the igraph c library--start with paths
path_igraph_library = IGraphs.LibIGraph.libigraph
path_igraph_lib = dirname(path_igraph_library)
path_igraph_headers = joinpath(dirname(path_igraph_lib), "include", "igraph")

# build the lib
igraph_c_lib = iGraphCLib(
    dir_bin,
    path_igraph_headers,
    path_igraph_lib,
)
@warn("Note! gcc architecture flag is set to arm64 in generate_c_lib!--this needs to come from the system.")

##  set some geospatial data directories and file paths, which depend on the config
dir_geo = check_path(joinpath(dir_data, "geo_$(geo_dataset.census_year)"), true)
dir_geo_shp = check_path(joinpath(dir_geo, "shp"), true)
dir_geo_adjmats = check_path(joinpath(dir_geo, "sparse_adjacency_matrices"), true)

# file paths
fp_csv_adjmat_out = joinpath(dir_geo_adjmats, geo_dataset.filename_adjmat)
fp_csv_similarity_fields = joinpath(dir_ref, "similarity_fields.csv")




########################################################
#   CREATE PATHS FOR REFERENCE FILES AND DATA TABLES   #
########################################################

# CENSUS DATA

##  set some ACS directories/filepaths
dir_acs = check_path(joinpath(dir_data, "ACS_$(geo_dataset.census_year)"), false)
dir_ref_acs = check_path(joinpath(dir_ref, "ACS_$(geo_dataset.census_year)"), false)

# pl94 data
dir_pl = check_path(joinpath(dir_data, "Census_$(geo_dataset.census_year)", "pl94"), false)
dir_pls_out = check_path(joinpath(dirname(dir_pl), "pl_csvs"), true)
dir_pls_out_completed = check_path(joinpath(dir_pls_out, "completed"), true)

# file paths
fp_csv_extraction_fields_acs = joinpath(dir_ref, "extraction_fields-acs_$(geo_dataset.census_year).csv")
fp_csv_extraction_fields_file_reduce = joinpath(dir_ref, "extraction_fields_2020_pl94_file_reduce.csv")

# load additional attributes
attribute_similarity_fields_group_id = AttributeTable(joinpath(dir_ref, "attribute_similarity_fields_group_id.csv"), :similarity_fields_group_id, Array{Symbol, 1}())


##  OUTPUT FOR CALIBRATION

fp_sql_calibration_database = joinpath(dir_out, "calibration_database_$(geo_dataset.state_abv)_$(geo_dataset.geo_level).sqlite")
