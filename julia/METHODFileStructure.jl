#=
module METHODFileStructure

using DataFrames

# local modules
using CensusGeoFunctions
using COIDataStructures
using SupportFunctions
using iGraphCInterfaces


export METHODFileStructure
=#


fp_file = abspath(@__FILE__)
@info("fp_file:\t'$(fp_file)''")



"""
Initialize the GeoLevel AttributeTable and the CensusStateGeoDataset.

# Constructs

```
initialize_geo_dataset(
    fp_attribute_table::String,
    configuration::Configuration,
    df_fips_info::DataFrame
)::Tuple{AttributeTable, CensusStateGeoDataset}
```


# Function Arguments

- `configuration`: the configuration struct used to define the geo dataset
- `fp_csv_fips_by_state`: file path to fips by state table


# Keyword Arguments

- `field_state_fips`: field in the table containing the state FIPS code
- `field_state_abv`: field in the table containing the two-letter state
    abbreviation
- `field_state_name`: field in the table containing the state name

"""
function initialize_fips_table(
    configuration::Configuration,
    fp_csv_fips_by_state::String;
    field_state_fips::Symbol = :STATE,
    field_state_abv::Symbol = :STUSAB,
    field_state_name::Symbol = :STATE_NAME
)::DataFrame

    # retrieve state and fips datasets
    query_fips_by_state = ""
    if configuration.get("table_retrieval_mode") == "sql"
        query_fips_by_state = "select $(field_state_fips), $(field_state_abv), $(field_state_name) from "
    end

    df_fips_by_state = get_table(
        configuration.get("table_retrieval_mode"),
        fp_csv_fips_by_state,
        query_fips_by_state
    )

    return df_fips_by_state
end



"""
Initialize the GeoLevel AttributeTable and the CensusStateGeoDataset.

# Constructs

```
initialize_geo_dataset(
    fp_attribute_table::String,
    configuration::Configuration,
    df_fips_info::DataFrame
)::Tuple{AttributeTable, CensusStateGeoDataset}
```

# Function Arguments
- `fp_attribute_table`: file path to geo level attribute table
- `configuration`: the configuration struct used to define the geo dataset
- `df_fips_info`: DataFrame containing a two-digit fips codes and two-letter
    abbreviations for each state
"""
function initialize_geo_dataset(
    fp_attribute_table::String,
    configuration::Configuration,
    df_fips_info::DataFrame
)::Tuple{AttributeTable, CensusStateGeoDataset}

    # get the geo_level attribute and the CensusStateGeoDataset
    attribute_geo_level = AttributeTable(
        fp_attribute_table,
        :geo_level,
        [:fips_code_length]
    )

    geo_dataset = CensusStateGeoDataset(
        configuration.get("state_abbreviation"),
        configuration.get("year_census"),
        configuration.get("coi_geo_level"),
        df_fips_info,
        attribute_geo_level
    )

    return attribute_geo_level, geo_dataset
end



"""
Create a c library structure to communicate with igraph.

# Constructs

```
iGraphCLib(
    dir_bin::String,
    dir_igraph_headers::String,
    dir_igraph_libs::String,
    fn_c_lib::String = "igraph_lib.c"
)
```


# Initialization Arguments

- `dir_bin`: output directory for compiled librariyes
- `configuration`: the configuration struct used to define the geo dataset
"""
function initialize_igraph_c_lib(
    dir_bin::String,
    configuration::Configuration
)::Union{iGraphCLib, Nothing}

    dir_igraph_headers = configuration.get("dir_igraph_headers")
    dir_igraph_libraries = configuration.get("dir_igraph_libraries")

    igraph_c_lib = nothing

    if !isa(dir_igraph_headers, Nothing) & ! isa(dir_igraph_libraries, Nothing)
        igraph_c_lib = iGraphCLib(
            dir_bin,
            dir_igraph_headers,
            dir_igraph_libraries
        )
    end

    return igraph_c_lib
end



"""
Initialize the similarity fields group id

# Constructs

```
initialize_geo_dataset(
    fp_attribute_table::String,
    configuration::Configuration,
    df_fips_info::DataFrame
)::Tuple{AttributeTable, CensusStateGeoDataset}
```


# Function Arguments

- `fp_similarity_fields_group_id`: file path to similarity fields group id CSV


# Keyword Arguments

- `key_similarity_fields_group_id`: key field to use in attribute table
"""
function initialize_similarity_fields_group_id(
    fp_similarity_fields_group_id::String;
    key_similarity_fields_group_id::Symbol = :similarity_fields_group_id
)::AttributeTable

    attribute_similarity_fields_group_id = AttributeTable(
        fp_similarity_fields_group_id,
        key_similarity_fields_group_id,
        Array{Symbol, 1}()
    )

    return attribute_similarity_fields_group_id

end


"""
The
"""
struct METHODFileStructure3
    fn_config::String
    attribute_geo_level::AttributeTable
    attribute_similarity_fields_group_id::AttributeTable
    config::Configuration
    df_fips_by_state::DataFrame
    dir::Function
    file_path::Function
    geo_dataset::CensusStateGeoDataset
    igraph_c_lib::iGraphCLib


    function METHODFileStructure3(
        fn_config::String = "coi_clustering.config"
    )

        ##  INITIALIZE KEY DIRECTORIES (INDEPENDENT OF CONFIG)

        dir_proj = dirname(dirname(fp_file))
        dir_data = check_path(joinpath(dirname(dir_proj), "data"), false)
        dir_bin = joinpath(dir_proj, "bin")
        dir_jl = joinpath(dir_proj, "julia")
        dir_out = check_path(joinpath(dir_proj, "out"), true)
        dir_out_img = check_path(joinpath(dir_out, "img"), true)
        dir_py = joinpath(dir_proj, "python")
        dir_ref = check_path(joinpath(dir_proj, "ref"), false)
        # set some file paths
        fp_config_cois = check_path(joinpath(dir_proj, fn_config), false)
        fp_csv_attribute_geo_level = joinpath(dir_ref, "attribute_geo_level.csv")
        fp_csv_fips_by_state = check_path(joinpath(dir_ref, "fips_by_state.csv"), false)
        fp_csv_similarity_fields = joinpath(dir_ref, "similarity_fields.csv")
        fp_csv_similarity_fields_group_id = joinpath(dir_ref, "attribute_similarity_fields_group_id.csv")


        ##  GET CONFIG

        config = Configuration(
            fp_config_cois,
            [
                :coi_geo_level,
                :similarity_function,
                :state_abbreviation,
                :table_retrieval_mode,
                :year_acs,
                :year_census
            ]
        )


        ##  INITIALIZE SOME OBJECTS

        df_fips_by_state = initialize_fips_table(
            config,
            fp_csv_fips_by_state
        )

        attribute_similarity_fields_group_id = initialize_similarity_fields_group_id(
            fp_csv_similarity_fields_group_id
        )

        attribute_geo_level, geo_dataset = initialize_geo_dataset(
            fp_csv_attribute_geo_level,
            config,
            df_fips_by_state
        )

        igraph_c_lib = initialize_igraph_c_lib(
            dir_bin,
            config
        )


        ##  SET SOME ADDITIONAL PATHS THAT (DEPENDENT ON CONFIG)

        # geographic data
        dir_geo = check_path(joinpath(dir_data, "geo_$(geo_dataset.census_year)"), true)
        dir_geo_shp = check_path(joinpath(dir_geo, "shp"), true)
        dir_geo_adjmats = check_path(joinpath(dir_geo, "sparse_adjacency_matrices"), true)
        # ACS diretories
        dir_acs = check_path(joinpath(dir_data, "ACS_$(geo_dataset.census_year)"), false)
        dir_ref_acs = check_path(joinpath(dir_ref, "ACS_$(geo_dataset.census_year)"), false)
        # pl94 data
        dir_pl = check_path(joinpath(dir_data, "Census_$(geo_dataset.census_year)", "pl94"), false)
        dir_pls_out = check_path(joinpath(dirname(dir_pl), "pl_csvs"), true)
        dir_pls_out_completed = check_path(joinpath(dir_pls_out, "completed"), true)
        # calibration
        fp_sql_calibration_database = joinpath(dir_out, "calibration_database_$(geo_dataset.state_abv)_$(geo_dataset.geo_level).sqlite")


        ##  SET ACCESS FUNCTIONS

        """
        Return the path to file structure directory `dir_name`. Set the keyword
            argument return_type = :all_dirs to retrieve a Vector{Symbol} of
            all available directories.
        """
        function dir(
            dir_name::Symbol;
            return_type::Symbol = :dir
        )::Union{String, Vector{Symbol}, Nothing}

            dict_dirs = Dict{Symbol, String}(
                :acs => dir_acs,
                :acs_ref => dir_ref_acs,
                :bin => dir_bin,
                :data => dir_data,
                :geodata => dir_geo,
                :geodata_adjacency_matrices => dir_geo_adjmats,
                :geodata_geometry => dir_geo_shp,
                :julia => dir_jl,
                :out => dir_out,
                :out_images => dir_out_img,
                :out_pl => dir_pls_out,
                :out_pl_completed => dir_pls_out_completed,
                :project => dir_proj,
                :python => dir_py,
                :ref => dir_ref
            )

            out_val = (return_type == :all_dirs) ? sort(collect(keys(dict_dirs))) : get(dict_dirs, dir_name, nothing)

            return out_val
        end


        """
        Return the path to file structure file `file_name` Set the keyword
            argument return_type = :all_paths to retrieve a Vector{Symbol} of
            all available file patbs.
        """
        function file_path(
            file_name::Symbol;
            return_type::Symbol = :file_path
        )::Union{String, Nothing}

            dict_fps = Dict{Symbol, String}(
                :configuration => fp_config_cois,
                :input_attribute_geo_level => fp_csv_attribute_geo_level,
                :input_fips_by_state => fp_csv_fips_by_state,
                :input_similarity_fields => fp_csv_similarity_fields,
                :output_calibration_database => fp_sql_calibration_database
            )

            out_val = (return_type == :all_paths) ? sort(collect(keys(dict_fps))) : get(dict_fps, file_name, nothing)

            return out_val
        end


        return new(
            fn_config,
            attribute_geo_level,
            attribute_similarity_fields_group_id,
            config,
            df_fips_by_state,
            dir,
            file_path,
            geo_dataset,
            igraph_c_lib
        )
    end

end


# end the module
#end
