
#########################
#    SET DIRECTORIES    #
#########################

# load required modules

# local modules
using CensusGeoFunctions
using DataStructures
using SupportFunctions
using iGraphCInterfaces


## high level directory structure
dir_proj = dirname(dirname(@__FILE__))
dir_data = check_path(joinpath(dirname(dir_proj), "data"), false)
dir_bin = joinpath(dir_proj, "bin")
dir_out = check_path(joinpath(dir_proj, "out"), true)
dir_out_img = check_path(joinpath(dir_out, "img"), true)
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
geo_dataset = CensusStateGeoDataset(
    config.get("state_abbreviation"),
    config.get("year_census"),
    config.get("coi_geo_level"),
    df_fips_by_state
)

##  setup the igraph c library
igraph_c_lib = iGraphCLib(
    dir_bin,
    "/usr/local/Cellar/igraph/0.9.5/include/igraph",
    "/usr/local/lib"
)


##  set some geospatial data directories and file paths, which depend on the config
dir_geo = check_path(joinpath(dir_data, "geo_$(geo_dataset.census_year)"), true)
dir_geo_shp = check_path(joinpath(dir_geo, "shp"), true)
dir_geo_adjmats = check_path(joinpath(dir_geo, "sparse_adjacency_matrices"), true)
# file paths
fp_csv_adjmat_out = joinpath(dir_geo_adjmats, geo_dataset.filename_adjmat)
fp_csv_similarity_fields = joinpath(dir_ref, "similarity_fields.csv")




#################################################
#   get some references files and data tables   #
#################################################

# TEMPORARY TURN OFF OF ACS


##  set some ACS directories/filepaths
dir_acs = check_path(joinpath(dir_data, "ACS_$(geo_dataset.census_year)"), false)
dir_ref_acs = check_path(joinpath(dir_ref, "ACS_$(geo_dataset.census_year)"), false)
#
fp_csv_extraction_fields_acs = joinpath(dir_ref, "extraction_fields-acs_$(geo_dataset.census_year).csv")
#=
#acs subdirectories
dir_acs_templates = check_path(joinpath(dir_acs, "$(year_acs)_5yr_Summary_FileTemplates"), false)
dir_acs_data = check_path(joinpath(dir_acs, "$(geo_dataset.state_name)_Tracts_Block_Groups_Only"), false)
dir_data_estimates = check_path(joinpath(dir_data, "preliminary_downscaled_estimates", "ACS-$(year_acs)_TO_CENSUS-$(geo_dataset.census_year)"), true)
=#

# pl94 data
dir_pl = check_path(joinpath(dir_data, "Census_$(geo_dataset.census_year)", "pl94"), false)
dir_pls_out = check_path(joinpath(dirname(dir_pl), "pl_csvs"), true)
dir_pls_out_completed = check_path(joinpath(dir_pls_out, "completed"), true)

fp_csv_extraction_fields_file_reduce = joinpath(dir_ref, "extraction_fields_2020_pl94_file_reduce.csv")

##  load attributes
attribute_geo_level = AttributeTable(joinpath(dir_ref, "attribute_geo_level.csv"), :geo_level, [:fips_code_length])
attribute_similarity_fields_group_id = AttributeTable(joinpath(dir_ref, "attribute_similarity_fields_group_id.csv"), :similarity_fields_group_id, Array{Symbol, 1}())


#=
##  define

# check that directories exist/make them if need be
for d_check in [dir_out, dir_out_img, dir_data_estimates, dir_pls_out, dir_pls_out_completed]
    if !ispath(d_check)
        mkdir(d_check)
    end
end


#######################
#    SET FILEPATHS    #
#######################

##  CSVs
fp_csv_acs_field_sequence_index = joinpath(dir_acs, "acs_field_sequence_index_$(year_acs).csv")
fp_csv_acs_geodat = joinpath(dir_acs_data, "g$(year_acs)5ca.csv")
fp_csv_adjacecy_index = joinpath(dir_data, "adjacency_index.csv")

fp_csv_aers_counts_stage_1 = joinpath(dir_out, "aers_counts_acs-$(year_acs)_to_census-$(year_census)_stage-1.csv")
fp_csv_aers_counts_stage_2 = joinpath(dir_out, "aers_counts_acs-$(year_acs)_to_census-$(year_census)_stage-2.csv")
fp_csv_aers_termination_status_stage_1 = joinpath(dir_out, "aers_termination_status_stage-1.csv")
fp_csv_aers_termination_status_stage_2 = joinpath(dir_out, "aers_termination_status_stage-2.csv")

fp_csv_attribute_census_sf1_table = joinpath(dir_ref, "attribute_census_sf1_table_id.csv")
fp_csv_attribute_demographic = joinpath(dir_ref, "attribute_demographic_id.csv")
fp_csv_attribute_household = joinpath(dir_ref_acs, "attribute_household_id.csv")
fp_csv_attribute_geo_unit = joinpath(dir_ref, "attribute_geo_unit.csv")
fp_csv_attribute_variable = joinpath(dir_ref_acs, "attribute_variable_id.csv")

fp_csv_ca_pl94_template = joinpath(dir_pl, "ca0000##SEGMENT##$(year_census).pl")
fp_csv_ca_pl_unused = joinpath(dir_data_estimates, "california_pl_94_data_codes-unused.csv")
fp_csv_composite_data_block_group = joinpath(dir_data_estimates, "composite_data-block_group.csv")
fp_csv_composite_data_tract = joinpath(dir_data_estimates, "composite_data-tract.csv")
fp_csv_codemap_sf1_aggregation = joinpath(dir_ref, "codemap_sf1_aggregation.csv")
fp_csv_codemap_sf1_to_acs = joinpath(dir_ref_acs, "codemap_sf1_to_acs.csv")
fp_csv_extraction_fields_acs = joinpath(dir_ref_acs, "extraction_fields-acs_$(year_acs).csv")
fp_csv_extraction_fields_file_reduce = joinpath(dir_ref, "extraction_fields_2020_pl94_file_reduce.csv")

fp_csv_geo_ca = joinpath(dir_acs, "geo_ca.csv")
fp_csv_out_constraint_matrix = joinpath(dir_data_estimates, "base_dasymmetric_constraints.csv")
fp_csv_preliminary_block_household_variable_estimates = joinpath(dir_data_estimates, "california_preliminary_block_household_variable_estimates.csv")
fp_csv_preliminary_block_population_variable_estimates = joinpath(dir_data_estimates, "california_preliminary_block_population_variable_estimates.csv")
fp_csv_ref_constraint_matrix_manual = joinpath(dir_ref_acs, "manual_dasymmetric_constraints.csv")
fp_csv_summing_matrix = joinpath(dir_ref, "summing_matrix-demographic_id.csv")


##  SHAPEFILEs
fp_shp_state_blocks = joinpath(dir_sblks, "state_blks$(year_census - 2000).shp")

##  OTHER TEXT FILES
fp_fwtxt_ca_pl94_geoheader = joinpath(dir_pl, "cageo$(year_census).pl")
fp_fwtxt_ca_sf1_geoheader = joinpath(dir_casf, "cageo$(year_census).sf1")

##  EXCEL FILES
fp_xlsx_acs_geodat_header = joinpath(dir_acs_templates, "$(year_acs)_SFGeoFileTemplate.xlsx")

=#
