
## MOVE TO CONFIG
# delimiter to separate ACS fields that need to be aggregated
delim_agg_fields = ";;"
# overwrite data if they exist?
overwrite_data_q = true
# overwrite fp_csv_ca_pl_unused if it exists?
overwrite_unused_fields_q = true
# use existing dataset in "build restore_existing_database_q" notebook?
restore_existing_database_q = false
# state to run
state = "CA"




#########################
#    SET DIRECTORIES    #
#########################

# load support functions
include("support_functions.jl")
include("census_geo_functions.jl")


####################
#    STRUCTURES    #
####################

struct AttributeTable

    fp_table::String
    key::Symbol
    fields_to_dict::Array{Symbol, 1}
    table
    field_maps

    function AttributeTable(fp_table::String, key::Symbol, fields_to_dict::Array{Symbol, 1})

        # verify table exists and check keys
        table = read_csv(check_path(fp_table, false), true)
        fields_to_dict = [x for x in fields_to_dict if x != key]
        check_fields!(table, [[key]; fields_to_dict])

        # check key
        if length(Set(table[:, key])) < nrow(table)
            error("Invalid key '$(key)' found in $(fp_table): the key is not unique. Check the table and specify a unique key.")
        end
        # next, create dict maps
        field_maps = Dict()
        for fld in fields_to_dict
            field_fwd = "$(key)_to_$(fld)"
            field_rev = "$(fld)_to_$(key)"

            field_maps[field_fwd] = build_dict(table[:, [key, fld]])
            # check for 1:1 correspondence before adding reverse
            vals_unique = Set(table[:, fld])
            if (length(vals_unique) == nrow(table))
                field_maps[field_rev] = build_dict(table[:, [fld, key]])
            end
        end

        return new(fp_table, key, fields_to_dict, table, field_maps)
    end
end



###################
#    FUNCTIONS    #
###################

##  get fips subcodes from larger code
function fips_component_from_fips(fips_str::String, geo_level::String, attribute_gl::AttributeTable)

    # check number of characters
    n = length(fips_str)

    if !(n in attribute_gl.table[:, :fips_code_length])
        error("Invalid fips code length '$(n)' in code '$(fips_str)'.")
    elseif !(lowercase(geo_level) in attribute_gl.table[:, :geo_level])
        str_valid = join("'".*attribute_gl.table[:, :geo_level].*"'", ", ", ", and ")
        error("Invalid geo_level '$(geo_level)': valid values include $(str_valid).")
    end

    len_substr = attribute_gl.field_maps["geo_level_to_fips_code_length"][geo_level]
    substr = (len_substr <= n) ? string(fips_str[1:len_substr]) : error("Invalid geo_level '$(geo_level)': the fips code is not long enough to extract that level")

    return substr
end
# multiple dispatch to array
function fips_component_from_fips(fips_str::Array{String, 1}, geo_level::String, attribute_gl::AttributeTable)

    # check number of characters
    n = Set(length.(fips_str))


    if !issubset(n, attribute_gl.table[:, :fips_code_length])
        error("Invalid fips code lengths found in array. Check to ensure all are valid.")
    elseif !(lowercase(geo_level) in attribute_gl.table[:, :geo_level])
        str_valid = join("'".*attribute_gl.table[:, :geo_level].*"'", ", ", ", and ")
        error("Invalid geo_level '$(geo_level)': valid values include $(str_valid).")
    end

    len_substr = attribute_gl.field_maps["geo_level_to_fips_code_length"][geo_level]

    if len_substr <= minimum(n)
        substrs = string.(SubString.(fips_str, 1, len_substr))
    else
        error("Invalid geo_level '$(geo_level)': some fips codes are not long enough to extract that level.")
    end

    return substrs
end


function read_adjmat(dir_adjmats::String, census_sgd::CensusStateGeoDataset, attribute_gl::AttributeTable, return_type::String = "DataFrame")

    fp_read = joinpath(dir_adjmats, census_sgd.adjmat_filename)

    if return_type == "FilePath"
        return fp_read
    elseif return_type == "DataFrame"

        fp_read = check_path(fp_read, false)

        # read the adjacency matrix, then check fields
        df_adjmat = read_csv(fp_read, true);
        field_i = Symbol("$(census_sgd.geo_key)_i")
        field_j = Symbol("$(census_sgd.geo_key)_j")
        fields_req = [field_i, field_j]
        check_fields!(df_adjmat, fields_req)

        # clean geoids
        strlen_geoid = attribute_geo_level.field_maps["geo_level_to_fips_code_length"][census_sgd.geo_level]
        for fld in fields_req
            df_adjmat[!, fld] = clean_geo_id.(df_adjmat[!, fld], strlen_geoid)
        end

        return df_adjmat
    end
end


## high level directory structure
dir_proj = dirname(dirname(@__FILE__))
dir_data = check_path(joinpath(dirname(dir_proj), "data"), false)
dir_bin = joinpath(dir_proj, "bin")
dir_out = check_path(joinpath(dir_proj, "out"), true)
dir_out_img = check_path(joinpath(dir_out, "img"), true)
dir_ref = check_path(joinpath(dir_proj, "ref"), false)


##  get configuration and do some data cleaning on the dictionary
fp_config_cois = check_path(joinpath(dir_proj, "coi_clustering.config"), false)
dict_coi_config = parse_config(fp_config_cois)
dict_coi_config["state_abbreviation"] = uppercase(dict_coi_config["state_abbreviation"])
dict_coi_config["table_retrieval_mode"] = lowercase(dict_coi_config["table_retrieval_mode"])


##  create the CensusStateGeoDataset object; start by retrieving FIPS table from CSV ro from SQL query
fp_csv_fips_by_state = check_path(joinpath(dir_ref, "fips_by_state.csv"), false)
if dict_coi_config["table_retrieval_mode"] == "csv"
    query_fips_by_state = ""
elseif dict_coi_config["table_retrieval_mode"] == "sql"
    field_state_fips = :STATE
    field_state_abv = :STUSAB
    field_state_name = :STATE_NAME
    # build query
    query_fips_by_state = "select $(field_state_fips), $(field_state_abv), $(field_state_name) from "
end
df_fips_by_state = get_table(dict_coi_config["table_retrieval_mode"], fp_csv_fips_by_state, query_fips_by_state)
geo_dataset = CensusStateGeoDataset(
    dict_coi_config["state_abbreviation"],
    dict_coi_config["year_census"],
    dict_coi_config["coi_geo_level"],
    df_fips_by_state
)


##  set some geospatial data directories and file paths, which depend on the config
dir_geo = check_path(joinpath(dir_data, "geo_$(geo_dataset.census_year)"), true)
dir_geo_shp = check_path(joinpath(dir_geo, "shp"), true)
dir_geo_adjmats = check_path(joinpath(dir_geo, "sparse_adjacency_matrices"), true)
# file paths
fp_csv_adjmat_out = joinpath(dir_geo_adjmats, geo_dataset.adjmat_filename)




#################################################
#   get some references files and data tables   #
#################################################

# TEMPORARY TURN OFF OF ACS

#=
##  set some ACS directories/filepaths
year_acs = dict_coi_config["year_acs"]
dir_acs = check_path(joinpath(dir_data, "ACS_$(year_acs)"), false)
dir_ref_acs = check_path(joinpath(dir_ref, "ACS_$(year_acs)"), false)
#acs subdirectories
dir_acs_templates = check_path(joinpath(dir_acs, "$(year_acs)_5yr_Summary_FileTemplates"), false)
dir_acs_data = check_path(joinpath(dir_acs, "$(geo_dataset.state_name)_Tracts_Block_Groups_Only"), false)
dir_data_estimates = check_path(joinpath(dir_data, "preliminary_downscaled_estimates", "ACS-$(year_acs)_TO_CENSUS-$(geo_dataset.census_year)"), true)
=#

# pl94 data
dir_pl = check_path(joinpath(dir_data, "Census_$(geo_dataset.census_year)", "pl94"), false)
dir_pls_out = check_path(joinpath(dirname(dir_pl), "pl_csvs"), true)
dir_pls_out_completed = check_path(joinpath(dir_pls_out, "completed"), true)


##  load attributes
attribute_geo_level = AttributeTable(joinpath(dir_ref, "attribute_geo_level.csv"), :geo_level, [:fips_code_length])
attribute_similarity_fields = AttributeTable(joinpath(dir_ref, "attribute_similarity_fields.csv"), :field, [:include, :weight_range_min, :weight_range_max, :weight_range_nominal])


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
