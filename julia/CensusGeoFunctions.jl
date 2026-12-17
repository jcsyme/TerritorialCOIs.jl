
# load required modules
using DataFrames
using Shapefile

#=
# local modules
using COIDataStructures
using ShapefileOperations
using SimilarityFieldObjects
using SupportFunctions

# export functions and structures
export CensusStateGeoDataset
export clean_geo_id
export get_state_geodata!
export fips_component_from_fip
=#

##########################
###                    ###
###    BUILD MODULE    ###
###                    ###
##########################

###################
#    FUNCTIONS    #
###################

##  get fips subcodes from larger code
function fips_component_from_fips(
    fips_str::String,
    geo_level::String,
    attribute_gl::AttributeTable
)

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
function fips_component_from_fips(
    fips_str::Array{String, 1},
    geo_level::String,
    attribute_gl::AttributeTable
)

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

##  dispatch to symbol for geo_level
function fips_component_from_fips(fips_str::String, geo_level::Symbol, attribute_gl::AttributeTable)
    return fips_component_from_fips(fips_str, String(geo_level), attribute_gl)
end
function fips_component_from_fips(fips_str::Array{String, 1}, geo_level::Symbol, attribute_gl::AttributeTable)
    return fips_component_from_fips(fips_str, String(geo_level), attribute_gl)
end


##  start with structures
struct CensusStateGeoDataset

    state_abv::String
    census_year::Int64
    geo_level::String
    df_census_reference::DataFrame
    attribute_table_geo_level::Union{AttributeTable, Nothing}
    build_grouped_census_data::Function
    clean_geoids_with_summary_levels::Function
    dict_fips_components::Dict{Symbol, Array{Int64, 1}}
    dict_fips_summary_level_codes::Dict{Symbol, String}
    dict_geo_repl::Dict{String, String}
    filename_acs5_base::String
    filename_acs5_geo::String
    filename_acs5_geofile_template::String
    filename_adjmat::String
    filename_pl94_base::String
    filename_pl94_field_index::String
    filename_pl94_geo::String
    filename_tigerline_base::String
    get_acs5_headers::Function
    get_fips_component::Function
    get_geo_crosswalk::Function
    get_headers::Function
    get_lrn_dictionaries::Function
    get_pl94_headers::Function
    get_pl94_table_number_from_filename::Function
    get_state_data!::Function
    get_table_info_from_filename::Function
    get_tl_centroids::Function
    key_geo::Symbol
    key_geo_by_year::Symbol
    key_logical_record::Symbol
    list_dataset_tables_in_dir::Function
    merge_acs_data_to_block_group::Function
    merge_acs_pl94_to_shared_df::Function
    merge_acs_to_shared_level::Function
    read_acs5_geodata::Function
    read_census_data::Function
    read_tl_shapefile::Function
    state_fips::String
    state_name::String
    url_acs5_summary_file_templates::String
    url_acs5_zip::String
    url_pl94_field_index::String
    url_pl94_zip::String
    url_tigerline_zip::String

    function CensusStateGeoDataset(
        state_abv::String,
        census_year::Int64,
        geo_level::String,
        df_census_reference::DataFrame,
        attribute_table_geo_level::Union{AttributeTable, Nothing}
    )
        # retrieve data to validate the dataset and set field names
        dict_geo_repl = Dict{String, String}(
            "block" => "tabblock",
            "tract" => "tract",
            "block_group" => "bg"
        )

        field_abv = :STUSAB
        field_name = :STATE_NAME
        field_fips = :STATE
        key_geo = :GEOID
        key_logical_record = :LOGRECNO

        # verify data frame
        fields_check = [field_abv, field_name, field_fips]
        if !issubset(fields_check, Symbol.(names(df_census_reference)))
            fields_missing = setdiff(Symbol.(names(df_census_reference)), fields_check)
            fields_missing = join("'".*String.(fields_missing).*"'", ", ")
            error("Missing fields in df_census_reference: fields $(fields_missing) not found.")
        end

        ##  VALIDITY CHECKS

        # get state info
        state_abv = (state_abv in df_census_reference[:, field_abv]) ? state_abv : error("Invalid state '$(state_abv)': state not found.")
        df_census_reference = filter(x -> (x[field_abv] == state_abv), df_census_reference)
        state_fips = clean_geo_id(df_census_reference[1, field_fips], 2)
        state_name = string(df_census_reference[1, field_name])
        # check the census year
        census_year = ((census_year > 2000) & (census_year%10 == 0)) ? census_year : error("Invalid Census year $(census_year): the year should be congruent to 0 modulo 10.")
        key_geo_by_year = Symbol("$(key_geo)$(census_year - 2000)")
        # check the geo level
        if !(geo_level in keys(dict_geo_repl))
            str_valid = join("'".*collect(keys(dict_geo_repl)).*"'", ", ", ", or ")
            error("Invalid geo_level '$(geo_level)': acceptable Census geo_level values are $(str_valid).")
        end

        # some filenames
        state_name_no_space = replace(state_name, " " => "")
        filename_acs5_base = "$(state_name_no_space)_Tracts_Block_Groups_Only"
        filename_acs5_geo = "g$(census_year)5$(lowercase(state_abv)).csv"
        filename_acs5_geofile_template = "2020_SFGeoFileTemplate.xlsx"
        filename_pl94_base = "$(lowercase(state_abv))$(census_year)"
        filename_pl94_field_index = "2020_PLSummaryFile_FieldNames.xlsx"
        filename_pl94_geo = "$(lowercase(state_abv))geo$(census_year).pl"
        filename_tigerline_base = "tl_$(census_year)_$(state_fips)_$(dict_geo_repl[geo_level])$(census_year - 2000)"
        filename_adjmat = "adjmat-$(filename_tigerline_base).csv"

        ##  internal use regular expressions
        valid_dataset_acs5 = [:e, :m]
        match_str_dacs5 = join(string.(valid_dataset_acs5), "|")
        # some regular expressions
        dict_census_dataset_to_table_regex = Dict{Symbol, Regex}(
            :pl94 => Regex("$(lowercase(state_abv))0(.+)$(census_year).pl"),
            :acs5 => Regex("$(match_str_dacs5)$(census_year)5$(lowercase(state_abv))(.+)000.txt")
        )
        for dataset in valid_dataset_acs5
            keyval = Symbol("acs5_$(dataset)")
            dict_census_dataset_to_table_regex[keyval] = Regex("$(dataset)$(census_year)5$(lowercase(state_abv))(.+)000.txt")
        end

        # assign some paths for download location
        url_acs5_summary_file_templates = "https://www2.census.gov/programs-surveys/acs/summary_file/$(census_year)/data/2020_5yr_Summary_FileTemplates.zip"
        url_acs5_zip = "https://www2.census.gov/programs-surveys/acs/summary_file/$(census_year)/data/5_year_by_state/$(filename_acs5_base).zip"
        url_tigerline_zip = "https://www2.census.gov/geo/tiger/TIGER$(census_year)PL/STATE/$(state_fips)_$(replace(uppercase(state_name), " " => "_"))/$(state_fips)/$(filename_tigerline_base).zip"
        url_pl94_field_index = "https://www2.census.gov/programs-surveys/decennial/rdo/about/2020-census-program/Phase3/SupportMaterials/$(filename_pl94_field_index)"
        url_pl94_zip = "https://www2.census.gov/programs-surveys/decennial/$(census_year)/data/01-Redistricting_File--PL_94-171/$(replace(state_name, " " => "_"))/$(filename_pl94_base).pl.zip"

        # fips code indices by level
        dict_fips_components = Dict{Symbol, Array{Int64, 1}}(
            :state => collect(1:2),
            :county => collect(3:5),
            :tract => collect(6:11),
            :block_group => collect(12:12),
            :block => collect(13:15)
        )
        # summary levels by fips type (relevant to our aggregation)--see https://mcdc.missouri.edu/geography/sumlevs/sumlev-master-list.csv
        dict_fips_summary_level_codes = Dict{Symbol, String}(
            :state => "040",
            :county => "050",
            :tract => "140",
            :block_group => "150",
            :block => "750"
        )




        ####################################
        #    FUNCTIONS - GENERAL CENSUS    #
        ####################################

        ##  get a part of a fips code
        function get_fips_component(
            fips_code::String,
            component::Symbol;
            return_type::Symbol = :partial_fips
        )

            ind = get(dict_fips_components, component, nothing)

            if !isa(ind, Nothing) & (length(fips_code) >= maximum(ind))
                out_val = (return_type == :partial_fips) ? fips_code[ind] : fips_code[1:maximum(ind)]
                return out_val
            else
                return nothing
            end
        end

        ##  a default implementation
        function get_fips_component(fips_code::String; kwargs...)
            return get_fips_component(fips_code, Symbol(geo_level); kwargs...)
        end

        # get a geo crosswalk from pl94 data
        function get_geo_crosswalk(
            dir_pldata::String
        )
            dir_pldata = check_path(dir_pldata, false)
            # read an empty dataset
            df_tmp = read_census_data(
                dir_pldata,
                Array{Symbol, 1}(),
                :pl94;
                return_levels = [:block]
            );
            df_tmp = df_tmp[:block]

            # new field
            for geo_level in [:block_group, :tract]
                field_new = Symbol(uppercase("$(key_geo)_$(geo_level)"))
                col_new = get_fips_component.(df_tmp[:, key_geo]; return_type = :full_fips)
                df_tmp[!, field_new] = col_new
            end

            return df_tmp
        end


        ##  get headers based on dataset
        function get_headers(dir_data::String, census_dataset::Symbol; kwargs...)
            # check inputs
            check_valid_values!(census_dataset, [:pl94, :acs5])

            # return based on type
            if (census_dataset == :pl94)
                dict_args = check_kwargs(get_pl94_headers; kwargs...)
                return get_pl94_headers(dir_data; dict_args...)
            elseif (census_dataset == :acs5)
                dict_args = check_kwargs(get_acs5_headers; kwargs...)
                return get_acs5_headers(dir_data; dict_args...)
            end
        end



        ##  get a table number/table type from PL94/ACS5 name
        function get_table_info_from_filename(
            fn::String,
            census_dataset::Symbol;
            dataset_acs5::Symbol = :e
        )
            # check dataset specification
            check_valid_values!(census_dataset, collect(keys(dict_census_dataset_to_table_regex)); func_str = "get_table_number_from_filename")
            check_valid_values!(dataset_acs5, [:e, :m]; func_str = "get_table_number_from_filename")
            # check match
            census_dataset = (census_dataset == :acs5) ? Symbol("$(census_dataset)_$(dataset_acs5)") : census_dataset
            regex_match = get(dict_census_dataset_to_table_regex, census_dataset, r"")
            m = (regex_match != r"") ? match(regex_match, fn) : nothing

            # start with default
            out = (-1 ,"")
            # check match + table number
            if !isa(m, Nothing)
                table_num = (census_dataset in [:pl94, :acs5_e, :acs5_m]) ? m.captures[1] : m.captures[2]
                table_num = tryparse(Int64, table_num)
                table_type = (census_dataset in [:pl94]) ? "" : string(dataset_acs5)

                out = !isa(table_num, Nothing) ? (table_num, table_type) : out
            end

            return out
        end

        ##  list census dataset tables located in a directory -- excludes geo header files
        function list_dataset_tables_in_dir(dir_read::String, census_dataset::Symbol)
            # check the specification of values
            check_valid_values!(census_dataset, collect(keys(dict_census_dataset_to_table_regex)))
            dir_read = check_path(dir_read, false)

            if dir_read == ""
                return []
            else
                regex = get(dict_census_dataset_to_table_regex, census_dataset, r"")
                if regex == ""
                    return []
                else
                    files_match = readdir(dir_read)
                    files_match = match.(regex, files_match)
                    files_match = files_match[isa.(files_match, RegexMatch)]

                    return [m.match for m in files_match]
                end
            end
        end



        #########################
        #    FUNCTIONS - ACS    #
        #########################

        # set some shared acs5 variables
        excel_acs5_headers_regex_match_headers_by_table = Regex("seq(.+).xlsx")
        excel_acs5_headers_sheet_name_geoheaders = "geographytemplate"

        """
            Methods:
            get_acs5_headers(
                dir_out::String;
                fn_wkbook_geoheaders::String = filename_acs5_geofile_template,
                regex_wkbook_match_headers::Regex = excel_acs5_headers_regex_match_headers_by_table,
                sheet_name_geoheaders::String = excel_acs5_headers_sheet_name_geoheaders,
                sheet_name_seqs::String = "e"
            )

            - dir_out: directory to store file headers

            - fn_wkbook_geoheaders: filename of excel workbook that stores headers

            - regex_wkbook_match_headers: regular expression to match in identifying workbooks with table data

            - sheet_name_geoheaders: sheet name in fn_wkbook_geoheaders that stores data

            - sheet_name_seqs: sheet name in each table workbook that stores headers of interest

        """
        function get_acs5_headers(
            dir_out::String;
            fn_wkbook_geoheaders::String = filename_acs5_geofile_template,
            regex_wkbook_match_headers::Regex = excel_acs5_headers_regex_match_headers_by_table,
            sheet_name_geoheaders::String = excel_acs5_headers_sheet_name_geoheaders,
            sheet_name_seqs::String = "e"
        )
            # initialize shared fields and dictionary out
            fields_shared = Array{String, 1}()
            init_fields_shared_q = true
            dict_acsseq_to_headers = Dict{Int64, Array{String, 1}}()

            # retrive the fields dataset as a dictionary TMPTMP-geo_dataset
            dir_acs_headers = get_state_data!(:acs5_summary_file_templates, dir_out)
            # get excel templates to read in
            acs_excels = [x for x in readdir(dir_acs_headers) if !occursin("\$", x)]
            dict_excel_seq_to_seq_tables = [match(regex_wkbook_match_headers, x) for x in acs_excels]
            dict_excel_seq_to_seq_tables = Dict([(tryparse(Int64, x.captures[1]), string(x.match)) for x in dict_excel_seq_to_seq_tables if !isa(x, Nothing)])

            ##  loop over sequences to get headers (pre-allocate)
            df_out = [DataFrame([ones(100)], [:tmp]) for x in keys(dict_excel_seq_to_seq_tables)]
            i = 1
            for seq in keys(dict_excel_seq_to_seq_tables)
                dict_tmp = get_excel_as_dict(joinpath(dir_acs_headers, dict_excel_seq_to_seq_tables[seq]))
                df_tmp = dict_tmp[sheet_name_seqs]
                dict_acsseq_to_headers[seq] = names(df_tmp)

                if init_fields_shared_q
                    fields_shared = names(df_tmp)
                    init_fields_shared_q = false
                else
                    fields_shared = intersect(fields_shared, names(df_tmp))
                end

                df_tmp = DataFrame(:field_acs5 => names(df_tmp))
                df_tmp[:, :seq_acs5] .= seq

                df_out[i] = df_tmp
                i += 1
            end

            # get geoheader fields
            dict_geoheader = get_excel_as_dict(joinpath(dir_acs_headers, fn_wkbook_geoheaders))
            fields_geoheader = (sheet_name_geoheaders in keys(dict_geoheader)) ? Symbol.(names(dict_geoheader[sheet_name_geoheaders])) : nothing

            # build output dataframe
            df_out = sort(vcat(df_out...), [:seq_acs5, :field_acs5])
            df_out = filter(x -> (!(x[:field_acs5] in fields_shared)), df_out)

            return dict_acsseq_to_headers, df_out, fields_geoheader, Symbol.(fields_shared)
        end
        # no storage
        function get_acs5_headers(kwargs...)
            # download the file, but remove it
            tuple_out = get_acs5_headers(pwd(); kwargs...)
            rm(filename_acs5_base, recursive = true)
            return tuple_out
        end

        ##  read geodata as a data frame
        function read_acs5_geodata(
            dir_out::String;
            headers_sheet_name::String = excel_acs5_headers_sheet_name_geoheaders
        )

            if !ispath(dir_out)
                @error ("Error in read_acs5_geodata: path '$(dir_out)' not found.")
            end

            # get headers from excel file
            dir_sf_templates = get_state_data!(:acs5_summary_file_templates, dir_acs)
            fp_df_geoheaders = joinpath(dir_sf_templates, filename_acs5_geofile_template)
            dict_headers = get_excel_as_dict(fp_df_geoheaders)
            headers = Symbol.(names(dict_headers[headers_sheet_name]))

            # read csv
            fp_df_geo = joinpath(dir_acs, filename_acs5_base, filename_acs5_geo)
            df_geo = read_csv(fp_df_geo, true)
            rename!(df_geo, headers)

            return df_geo
        end




        ##########################
        #    FUNCTIONS - PL94    #
        ##########################

        # set some shared pl94 variables
        excel_pl94_headers_sheet_name_geoheaders = "$(census_year) P.L. Geoheader Fields"
        excel_pl94_headers_regex_match_headers_by_table = Regex("2020 P.L. Segment (.+) Fields")

        ##  convert raw GEOIDS from PL94 dataset
        function clean_geoids_with_summary_levels(
            vec_ids::Array{String, 1};
            fips_st::String = state_fips,
            keep_levels::Array{Symbol, 1} = Array{Symbol, 1}(),
            code_split::String = "US"
        )

            # set of valid levels to include
            valid_levels = intersect(collect(keys(dict_fips_summary_level_codes)), collect(keys(dict_fips_components)))
            keep_levels = intersect(keep_levels, valid_levels)
            keep_levels = (length(keep_levels) == 0) ? valid_levels : keep_levels
            #
            set_fips_lengths = Set(maximum.(get.((dict_fips_components, ), keep_levels, 0)))
            set_fips_sumlevels = Set(get.((dict_fips_summary_level_codes, ), keep_levels, "000"))

            # split, then check length and summary level -  set limit = 2 to split first from left (there are some codes with the splitter showing later on)
            array_geoids_split = permutedims(hcat(split.(vec_ids, code_split, limit = 2)...))
            vec_sumlevs = string.(array_geoids_split[:, 1])
            vec_geoids = string.(array_geoids_split[:, 2])

            # indices of valid components
            inds_geoids_length_ok = findall(x -> ((length(x) in set_fips_lengths) & (x[1:2] == fips_st)), vec_geoids)
            inds_geoids_sumlev_ok = findall(x -> (x[1:3] in set_fips_sumlevels), vec_sumlevs)
            vec_geoids_defined = vec_geoids[sort(intersect(inds_geoids_length_ok, inds_geoids_sumlev_ok))]

            return vec_geoids, vec_geoids_defined
        end


        """
            Methods:
            get_pl94_headers(census_state_geo_data::CensusStateGeoDataset, dir_out::String)
            get_pl94_headers(dir_out::String)
            get_pl94_headers()

            - census_state_geo_data: CensusStateGeoDataset object

            - dir_out: directory to store file headers

            *if running without specifying census_state_geo_data, will run using CensusStateGeoDataset.url_pl94_field_index

            *if dir_out is not specified, the file will be downloaded to the current working directory and removed afterwards

        """
        function get_pl94_headers(
            url_pl94_headers::String,
            dir_out::String;
            sheet_name_geoheaders::String = excel_pl94_headers_sheet_name_geoheaders,
            regex_sheet_name_match_headers::Regex = excel_pl94_headers_regex_match_headers_by_table
        )
            # initialize shared fields and dictionary out
            fields_shared = Array{String, 1}()
            init_fields_shared_q = true
            dict_pltable_to_headers = Dict{Int64, Array{String, 1}}()

            # retrive the fields dataset as a dictionary
            fp_pl94_headers = retrieve_remote_file!(url_pl94_headers, dir_out)
            dict_excel_headers = get_excel_as_dict(fp_pl94_headers)

            # get some sheet information
            sheet_names = collect(keys(dict_excel_headers))
            dict_pl_table_to_sheet_name = Dict{Int64, String}()
            # update the dictionary to map the pl94 table number to the sheet name
            for sheet_name in sheet_names
                sheet_name_match = match(regex_sheet_name_match_headers, sheet_name)
                if sheet_name_match != nothing
                    table_num = tryparse(Int64, sheet_name_match.captures[1])
                    if isa(table_num, Int64)
                        dict_pl_table_to_sheet_name[table_num] = sheet_name
                    end
                end
            end

            # get geoheader fields
            fields_geoheader = (sheet_name_geoheaders in keys(dict_excel_headers)) ? Symbol.(names(dict_excel_headers[sheet_name_geoheaders])) : nothing

            ##  loop to build (1) long data frame mapping each PL94 data field to its appropriate table and (2) a dictionary of headers by table file
            df_out = []
            for pl_table in keys(dict_pl_table_to_sheet_name)
                df_tmp = dict_excel_headers[dict_pl_table_to_sheet_name[pl_table]]
                dict_pltable_to_headers[pl_table] = names(df_tmp)

                if init_fields_shared_q
                    fields_shared = names(df_tmp)
                    init_fields_shared_q = false
                else
                    fields_shared = intersect(fields_shared, names(df_tmp))
                end

                df_tmp = DataFrame(:field_pl94 => names(df_tmp))
                df_tmp[:, :table_pl94] .= pl_table

                push!(df_out, df_tmp)
            end

            df_out = sort(vcat(df_out...), [:table_pl94, :field_pl94])
            df_out = filter(x -> (!(x[:field_pl94] in fields_shared)), df_out)

            return dict_pltable_to_headers, df_out, fields_geoheader, Symbol.(fields_shared)
        end

        # most generally used dispatch
        function get_pl94_headers(dir_out::String; kwargs...)
            return get_pl94_headers(url_pl94_field_index, dir_out; kwargs...)
        end
        # no storage
        function get_pl94_headers(kwargs...)
            # download the file, but remove it
            tuple_out = get_pl94_headers(url_pl94_field_index, pwd(); kwargs...)
            rm(filename_pl94_field_index)

            return tuple_out
        end


        ##  function to get the table number from a file name -- assume fixed with
        function get_pl94_table_number_from_filename(
            state_abv::String,
            census_year::Int64,
            fn::String;
            string_width = 14
        )

            table_num = tryparse(Int64, SubString(fn, 3, 7))
            state_sub = string(SubString(fn, 1, 2))
            cenyr_sub = string(SubString(fn, 8, 11))

            if isa(
                table_num, Int64
            ) & (
                length(fn) == string_width
            ) & (
                lowercase(state_abv) == state_sub
            ) & (
                cenyr_sub == string(census_year)
            )
                return table_num
            else
                return -1
            end
        end
        # some dispatches
        function get_pl94_table_number_from_filename(
            geodataset::CensusStateGeoDataset,
            fn::String;
            kwargs...
        )
            return get_pl94_table_number_from_filename(geodataset.state_abv, geodataset.census_year, fn; kwargs...)
        end



        ##########################################################
        #    READ IN ACS OR PL-94 DATA USING read_census_data    #
        ##########################################################

        ##  function to read in pl94 or acs5 data
        """
            Read PL-94 or ACS-5 datasets
        """
        function read_census_data(
            dir_data::String,
            fields_extract::Array{Symbol, 1},
            census_dataset::Symbol;
            dataset_acs5::Symbol = :e,
            dir_csvs_out_completed::String = "",
            fields_extract_geo::Array{Symbol, 1} = Array{Symbol, 1}(),
            fields_extract_ind::Array{Symbol, 1} = Array{Symbol, 1}(),
            overwrite_csvs_q::Bool = false,
            return_levels::Array{Symbol} = Array{Symbol, 1}()
        )

            # set up some dictionaries based on the dataset
            dict_delims = Dict{Symbol, String}(
                :pl94 => "|",
                :acs5 => ","
            )
            dict_fields_geo_default = Dict{Symbol, Array{Symbol, 1}}(
                :pl94 => [key_logical_record, key_geo],
                :acs5 => [key_logical_record, key_geo]
            )
            dict_fields_ind_default = Dict{Symbol, Array{Symbol, 1}}(
                :pl94 => [key_logical_record],
                :acs5 => [key_logical_record]
            )
            dict_fn_geo = Dict{Symbol, String}(
                :pl94 => filename_pl94_geo,
                :acs5 => filename_acs5_geo
            )
            dict_matchstr_file_ext = Dict{Symbol, Regex}(
                :pl94 => Regex("(.+).pl"),
                :acs5 => Regex("(.+)000.txt")
            )
            dict_print_valid = Dict{Symbol, String}(
                :pl94 => "PL-94",
                :acs5 => "ACS5"
            )



            # run some checks and notify
            check_valid_values!(census_dataset, collect(keys(dict_print_valid)))
            check_valid_values!(dataset_acs5, [:e, :m])
            @info ("Starting read of $(dict_print_valid[census_dataset]) data for state '$(state_name)'")

            # set extraction fields and return levels
            fields_extract_geo = choose_extraction_fields(fields_extract_geo, dict_fields_geo_default[census_dataset])
            fields_extract_ind = choose_extraction_fields(fields_extract_ind, dict_fields_ind_default[census_dataset])
            return_levels = choose_extraction_fields(return_levels, [Symbol(geo_level)]; fields_all = collect(keys(dict_fips_components)))

            # get information about the dataset + headers
            dir_data_state = get_state_data!(census_dataset, dir_data)
            dict_headers_by_table, df_field_index, fields_geodataset, fields_index = get_headers(dir_data, census_dataset; sheet_name_seqs = string(dataset_acs5))
            fields_index = intersect(fields_extract_ind, fields_index)

            # read files to convert
            census_dataset_conv = (census_dataset == :acs5) ? Symbol("$(census_dataset)_$(dataset_acs5)") : census_dataset
            files_convert = string.([list_dataset_tables_in_dir(dir_data_state, census_dataset_conv); [get(dict_fn_geo, census_dataset, "")]])

            # if a path is specified for output CSVs, turn on write_csv_q
            write_csv_q = false
            dir_csvs_out_cur = ""
            if ispath(dir_csvs_out_completed)
                write_csv_q = true
                dir_csvs_out_cur = joinpath(dir_csvs_out_completed, "csvs_$(state)")
                # clean and create output directory
                if !ispath(dir_csvs_out_cur)
                    mkdir(dir_csvs_out_cur)
                else
                    if overwrite_csvs_q
                        rm(dir_csvs_out_cur, recursive = true)
                        mkdir(dir_csvs_out_cur)
                    end
                end
            end


            ##  loop over files and lines in files to build data frames

            # some loop initialization
            init_geo_q = true
            df_geo = DataFrame()
            df_data = DataFrame()

            # loop over the conversion files
            for fn in files_convert

                # file paths
                fn_read_base = string(split(fn, ".")[1])
                fn_write = fn_read_base*".csv"
                fp_read = joinpath(dir_data_state, fn)

                # get table number (asume it is fixed with) and check for file type
                table_num, subtable = get_table_info_from_filename(fn, census_dataset)
                skip_q = false

                if (table_num > 0)
                    # field of new field headers
                    fields_fn = Symbol.(dict_headers_by_table[table_num])
                elseif fn == dict_fn_geo[census_dataset]
                    fields_fn = Symbol.(fields_geodataset)
                else
                    skip_q = true
                    @info ("File $(fn) not defined in $(dict_print_valid[census_dataset]) dataset. Skipping...")
                end

                if !skip_q
                    # fields to use in headers
                    fields_fn_head_index = (fn == dict_fn_geo[census_dataset]) ? intersect(fields_extract_geo, fields_fn) : intersect(fields_index, fields_fn)
                    fields_fn_head_data = (fn == dict_fn_geo[census_dataset]) ? [] : intersect(fields_extract, fields_fn)

                    fp_write = write_csv_q ? joinpath(dir_csvs_out_cur, fn_write) : ""

                    # don't run this if there is reason to
                    if ((length(fields_fn_head_data) > 0) & (fn != dict_fn_geo[census_dataset])) | write_csv_q | (fn == dict_fn_geo[census_dataset])

                        @info ("\n\tStarting file '$(fn)':\n")

                        # read the data frame and write if specified
                        dict_split = Dict(
                            :index => Dict(
                                :fields => fields_fn_head_index,
                                :array_type => :string
                            ),
                            :data => Dict{}(
                                :fields => fields_fn_head_data,
                                :array_type => :int
                            )
                        )

                        df_cur = read_file_to_df_and_write(
                            fp_read,
                            dict_split,
                            Symbol.(fields_fn);
                            delimiter = dict_delims[census_dataset],
                            fp_write = fp_write,
                            overwrite_q = overwrite_csvs_q
                        );

                        if (fn != dict_fn_geo[census_dataset])
                            if init_geo_q
                                df_data = df_cur
                                init_geo_q = false
                            else
                                df_data = innerjoin(df_data, df_cur, on = fields_index)
                            end
                        else
                            df_geo = df_cur
                        end

                        @info ("\nFile '$(fn)' complete.")
                    end

                    if write_csv_q
                        close(file_write)
                    end
                end
            end


            ##  next, merge and aggregate

            # join and prepare geo ids
            if nrow(df_data) > 0
                df_data = leftjoin(df_data, df_geo; on = Symbol.(intersect(names(df_data), names(df_geo))))
            else
                df_data = df_geo
            end
            filter!(x -> (!(x[key_geo] === missing)), df_data)
            df_data[!, key_geo] = string.(df_data[!, key_geo])
            # clean geo ids and filter on defined ids
            clean_geo_ids, valid_geo_ids = clean_geoids_with_summary_levels(df_data[:, key_geo])
            df_data[!, key_geo] = clean_geo_ids
            df_data = innerjoin(DataFrame([valid_geo_ids], [key_geo]), df_data; on = [key_geo])
            select!(df_data, Not(key_logical_record))


            # finally, split by code length into different levels

            @info ("Splitting output into levels $(print_valid_values(return_levels))")
            dict_df_by_lev = Dict{Symbol, DataFrame}()
            lengths_code = length.(df_data[:, key_geo])
            for lev in return_levels
                m = maximum(dict_fips_components[lev])
                row_inds = findall(x -> (x == m), lengths_code)
                dict_df_by_lev[lev] = df_data[row_inds, :]
            end

            @info ("Done.")

            return dict_df_by_lev
        end



        ##################################
        #    FUNCTIONS - GENERAL DATA    #
        ##################################

        ##
        function build_grouped_census_data(
            dict_dirs::Dict{Symbol, String},
            similarity_fields::SimilarityFields;
            return_level::Symbol = Symbol(geo_level),
            aggregate_fields_from_sim_fields::Bool = true,
            kwargs...
        )
            # get shared datasets
            datasets = collect(intersect(keys(dict_dirs), keys(similarity_fields.dict_dataset_to_raw_fields)))
            check_valid_values!(collect(datasets), [:acs5, :pl94])

            # read the datasets
            dict_datasets = Dict()
            for dataset in datasets
                if (dataset == :acs5)
                    # default to return both
                    return_levels_cur = [:block_group, :tract]
                else
                    return_levels_cur = [return_level]
                end
                #return_level_cur = (!(dataset in [:pl94]) & (return_level == :block)) ? :block_group : return_level
                dict_datasets[dataset] = read_census_data(
                    dict_dirs[dataset],
                    similarity_fields.dict_dataset_to_raw_fields[dataset],
                    dataset;
                    return_levels = return_levels_cur
                )
            end

            # put together the output
            if issubset([:acs5, :pl94], datasets)
                df_out = merge_acs_pl94_to_shared_df(
                    dict_datasets[:acs5],
                    dict_datasets[:pl94],
                    return_level
                )
            elseif (length(datasets) == 1)
                # get the output data frame
                ds = datasets[1]
                df_out = dict_datasets[ds]
                if ds == :acs5
                    dict_kwargs = check_kwargs(merge_acs_to_shared_level; kwargs...)
                    dict_field_to_level, df_out = merge_acs_to_shared_level(df_out, return_level; dict_kwargs...)
                else
                    return_level_cur = collect(keys(df_out))[1]
                    df_out = df_out[return_level_cur]
                    # put the field to level dictionary together
                    nms = Symbol.(names(df_out))
                    pop!(nms, key_geo)
                    dict_field_to_level = Dict(zip(nms, [return_level_cur for x in 1:length(nms)]))
                end
                dict_field_to_source = Symbol.(setdiff(names(df_out), [String(key_geo)]))
                dict_field_to_source = Dict(zip(dict_field_to_source, [ds for x in 1:length(dict_field_to_source)]))

                df_out = (dict_field_to_level, dict_field_to_source, df_out)
            end

            # aggreate to new similarity fields?
            if aggregate_fields_from_sim_fields & similarity_fields.add_new_sum_fields

                @info("Aggregate similarity fields found in build_grouped_census_data and aggregate_fields_from_sim_fields == true. Aggregating to new fields.\n\tNote that aggregate fields should be defined in similarity_fields.attribute_similarity_fields_group_id in order to be used.")

                # get summing dictionary
                dict_sum_info = Dict{Symbol, Array{Symbol, 1}}()
                for field_targ in keys(similarity_fields.dict_similarity_fields_to_raw_fields)
                    fields_source = similarity_fields.dict_similarity_fields_to_raw_fields[field_targ]
                    # use dict_field_to_level to get existing levels
                    levels = get.((df_out[1], ), fields_source, nothing)
                    if (length(Set(levels)) == 1) & !(nothing in levels)
                        dict_sum_info[field_targ] = fields_source
                    else
                        @error("\tTarget aggregation field '$(field_targ)' dropped from aggregation: fields associated with different Census levels cannot be combined.")
                    end
                end

                # aggregate
                df_agg = aggregate_df_columns_from_dict(df_out[3], dict_sum_info; force_int_q = true)
                df_out = (df_out[1], df_out[2], df_agg)
            end

            return df_out

        end


        ##  get dictionaries of LOGRECNOs and levels
        function get_lrn_dictionaries(dir_out::String)

            # read geodata
            df_geo_acs = read_acs5_geodata(dir_out)
            dict_lrns = Dict()
            dict_lrns_by_lev = Dict()

            for lev in keys(dict_fips_summary_level_codes)
                lev_summary = tryparse(Int64, dict_fips_summary_level_codes[lev])
                lrns_cur = filter(x -> (x[:SUMLEVEL] == lev_summary), df_geo_acs)[:, :LOGRECNO]

                dict_lrns = merge(dict_lrns, Dict(zip(lrns_cur, [lev for x in lrns_cur])))
                dict_lrns_by_lev[lev] = lrns_cur
            end

            return dict_lrns, dict_lrns_by_lev
        end


        ##  get_state_data! checks for Census data and downloads & decompresses it if it is not available
        """
            get_state_data!(census_data::Symbol, dir_out::String, overwrite_q::Bool = false, unzip_q::Bool = true)

            - census_data: dataset to get state-level data for
            - dir_out: directory to store downloaded zips and file
            - overwrite_q: (default = false) overwrite existing data if it is found?
            - unzip_q: (default = true) unzip compressed files?

        """
        function get_state_data!(
                census_data::Symbol,
                dir_out::String,
                overwrite_q::Bool = false,
                unzip_q::Bool = true
            )

            # specify datasets to download
            dict_data_type_to_url = Dict{Symbol, String}(
                :tiger_line => url_tigerline_zip,
                :pl94 => url_pl94_zip,
                :acs5 => url_acs5_zip,
                :acs5_summary_file_templates => url_acs5_summary_file_templates
            )
            if !(census_data in keys(dict_data_type_to_url))
                valid_keys = print_valid_values(keys(dict_data_type_to_url))
                error("Dataset '$(census_data)' not defined. Valid options are: $(valid_keys)")
            end

            ##  define census-specific file names and remote paths
            url_download = dict_data_type_to_url[census_data]
            fn_download = basename(url_download)
            fn_download_base = replace(fn_download, get_file_extension(fn_download) => "")

            # download and unzip data if necessary (returns file path)
            fp_return = retrieve_remote_file!(url_download, dir_out; overwrite_q = overwrite_q, decompress_q = unzip_q)

            # return path (return zip if unzipping is turned off)
            fp_return = joinpath(dir_out, fn_download_base)
            if !ispath(fp_return)
                fp_return = joinpath(dir_out, fn_download)
            end

            return fp_return
        end


        #  merge the acs output dictionary to the block_group level by either allocation or tract-level totals
        function merge_acs_data_to_block_group(
            dict_data_acs::Dict{Symbol,DataFrame},
            drop_zero_fields::Bool = false
        )

            # get fields to check
            fields_geo = [key_geo]
            fields_data = sort(collect(setdiff(Symbol.(intersect(names.(values(dict_data_acs))...)), fields_geo)))
            levels_by_field = [:block_group for x in fields_data]
            mask_tract = zeros(length(levels_by_field))

            # check keys (needs at least block_group)
            check_keys!(dict_data_acs, [:block_group])
            ordered_levels = [:block_group, :tract]
            ordered_levels = [x for x in ordered_levels if x in keys(dict_data_acs)]

            # initialization, then loop over fields to check level
            fields_drop = []
            merge_tract_to_bg_q = (:tract in ordered_levels)

            for fld in enumerate(fields_data)

                i, fld = fld
                drop_q = false
                potential_tract_level_var_q = false

                for lev in ordered_levels
                    s_vals = Set(dict_data_acs[lev][:, fld])

                    if (lev == :block_group)
                        # no action if there are multiple values; here, assume it's at block group level and we don't have to modify levels_by_field
                        potential_tract_level_var_q = ((length(s_vals) == 1) & (0 in s_vals))
                        drop_q = potential_tract_level_var_q ? !merge_tract_to_bg_q : drop_q
                    elseif (lev == :tract)
                        if potential_tract_level_var_q
                            drop_q = drop_q | ((length(s_vals) == 1) & (0 in s_vals))
                            levels_by_field[i] = !drop_q ? :tract : levels_by_field[i]
                            mask_tract[i] = 1
                        end
                    end
                end

                drop_q ? push!(fields_drop, fld) : nothing
            end


            # get field levels and split
            dict_field_to_level = Dict(zip(fields_data, levels_by_field))

            if merge_tract_to_bg_q
                # get indices
                inds_tract = findall(x -> (x == 1), mask_tract)
                inds_bg = sort(collect(setdiff(1:length(fields_data), inds_tract)))
                fields_bg = fields_data[inds_bg]
                fields_tract = fields_data[inds_tract]
                # initialize output and join
                df_out = copy(dict_data_acs[:block_group][:, [[key_geo]; fields_bg]])
                field_merge_tract = Symbol("$(key_geo)_TRACT")
                df_out[!, field_merge_tract] = fips_component_from_fips.(df_out[!, key_geo], "tract", (attribute_table_geo_level, ))
                df_out = leftjoin(df_out, dict_data_acs[:tract][:, [[key_geo]; fields_tract]], on = (field_merge_tract => key_geo))
                # drop geoid tract
                select!(df_out, Not([field_merge_tract]))
            else
                df_out = dict_data_acs[:block_group]
            end

            drop_zero_fields ? select!(df_out, Not(fields_drop)) : nothing
            return dict_field_to_level, df_out
        end


        ##  merge acs to pl94
        function merge_acs_pl94_to_shared_df(
            dict_data_acs::Dict{Symbol,DataFrame},
            dict_data_pl94::Dict{Symbol,DataFrame},
            level::Symbol;
            kwargs...
        )

            field_geo = key_geo
            # level has to be in pl94 (if block)
            check_valid_values!([level], [:block, :block_group, :tract])
            check_keys!(dict_data_pl94, [level])
            if (level == :block)
                merge_acs_keys_q = check_keys!(dict_data_acs, [:block_group]; throw_error_q = false) | check_keys!(dict_data_acs, [:tract]; throw_error_q = false)
                !merge_acs_keys_q ? @error("No valid ACS keys found to merge to a block.") : nothing
            else
                check_keys!(dict_data_acs, [level])
                merge_acs_keys_q = true
            end

            #
            if level == :block
                level_acs = (:block_group in keys(dict_data_acs)) ? :block_group : :tract
            else
                level_acs = level
            end

            # get the pl94 and acs dataframes, build field dictionary, then check shared fields
            df_pl = copy(dict_data_pl94[level])
            dict_field_to_level = Dict(zip(Symbol.(names(df_pl)), [level for x in 1:ncol(df_pl)]))
            pop!(dict_field_to_level, key_geo)
            # get acs data and merge field to level dictionary
            dict_field_to_level_acs, df_acs = merge_acs_to_shared_level(dict_data_acs, level_acs; kwargs...)
            dict_field_to_level = merge(dict_field_to_level, dict_field_to_level_acs)

            fields_shared = Symbol.(collect(intersect(Set(names(df_pl)), Set(names(df_acs)))))
            if length(fields_shared) > 1
                # default to select pl94
                fields_drop_acs = setdiff(Symbol.(names(df_acs)), [field_geo])
                select!(df_acs, Not(fields_drop_acs))
            end

            if merge_acs_keys_q
                # prepare pl94 for merge
                field_merge_temp = Symbol("$(field_geo)_MERGE")
                df_pl[!, field_merge_temp] = fips_component_from_fips.(df_pl[!, field_geo], level_acs, (attribute_table_geo_level, ))
                # dictionary of field sources
                fields_pl = setdiff(Symbol.(names(df_pl)), [field_geo])
                fields_acs = setdiff(Symbol.(names(df_acs)), [field_geo])
                dict_field_to_source = Dict(zip(fields_pl, [:pl94 for x in fields_pl]))
                dict_field_to_source = merge(dict_field_to_source, Dict(zip(fields_acs, [:acs5 for x in fields_acs])))
                pop!(dict_field_to_source, field_merge_temp)
                # merge
                df_pl = leftjoin(df_pl, df_acs, on = (field_merge_temp => field_geo))
                select!(df_pl, Not([field_merge_temp]))

                #
                # PLACEHOLDER: SUPPORT FOR OTHER MERGES, INCLUDING SCALING
                #

            end

            return dict_field_to_level, dict_field_to_source, df_pl
        end


        ##  merge acs to a shared level
        function merge_acs_to_shared_level(
            dict_data_acs::Dict{Symbol,DataFrame},
            level::Symbol;
            kwargs...
        )
            # check that the level
            check_keys!(dict_data_acs, [level])

            if level == :tract
                nms = Symbol.(names(dict_data_acs[level]))
                dict_field_to_level = Dict(zip(nms, [level for x in nms]))
                pop!(dict_field_to_level, key_geo)
                return dict_field_to_level, dict_data_acs[level]
            elseif level == :block_group
                return merge_acs_data_to_block_group(dict_data_acs; kwargs...)
            end
        end



        ################################
        #    FUNCTIONS -- SHAPEFILE    #
        ################################

        ##  read the shapefile associated with the dataset
        #       -- must be defined before get_tl_centroids
        function read_tl_shapefile(
            dir_shp::String;
            return_path_only::Bool = false,
        )
            # check the shape path
            dir_shp = check_path(dir_shp, false)

            # get data if needed
            dir_shape_level = get_state_data!(:tiger_line, dir_shp)
            fp_shp = joinpath(dir_shape_level, "$(filename_tigerline_base).shp")
            fp_shp = check_path(fp_shp, false)

            return_path_only && (return fp_shp)

            # read the table, then calculate centroids
            table_shp = Shapefile.Table(fp_shp)

            return table_shp
        end



        ##  expand to use geodata as input
        function get_tl_centroids(
            dir_shp::String;
            rename_to_geodata_key::Bool = true,
            field_geo_key::Symbol = key_geo_by_year
        )
            # read the table, then calculate centroids
            table_shp = read_tl_shapefile(dir_shp; )
            df_out = get_shp_centroids(table_shp, key_geo_by_year)

            # rename key if specified
            rename_to_geodata_key ? rename!(df_out, Dict(field_geo_key => key_geo)) : nothing

            return df_out
        end


        


        return new(
            state_abv,
            census_year,
            geo_level,
            df_census_reference,
            attribute_table_geo_level,
            build_grouped_census_data,
            clean_geoids_with_summary_levels,
            dict_fips_components,
            dict_fips_summary_level_codes,
            dict_geo_repl,
            filename_acs5_base,
            filename_acs5_geo,
            filename_acs5_geofile_template,
            filename_adjmat,
            filename_pl94_base,
            filename_pl94_field_index,
            filename_pl94_geo,
            filename_tigerline_base,
            get_acs5_headers,
            get_fips_component,
            get_geo_crosswalk,
            get_headers,
            get_lrn_dictionaries,
            get_pl94_headers,
            get_pl94_table_number_from_filename,
            get_state_data!,
            get_table_info_from_filename,
            get_tl_centroids,
            key_geo,
            key_geo_by_year,
            key_logical_record,
            list_dataset_tables_in_dir,
            merge_acs_data_to_block_group,
            merge_acs_pl94_to_shared_df,
            merge_acs_to_shared_level,
            read_acs5_geodata,
            read_census_data,
            read_tl_shapefile,
            state_fips,
            state_name,
            url_acs5_summary_file_templates,
            url_acs5_zip,
            url_pl94_field_index,
            url_pl94_zip,
            url_tigerline_zip
        )
    end


    #####################################
    #    DEFINE SUPPORTING FUNCTIONS    #
    #####################################




end



##  clean_geo_id converts integers to the FIPS-style code of length length_field
function clean_geo_id(geo_id::Int64, length_field::Int64)

    str_out = string(geo_id)
    m = maximum([length_field - length(str_out), 0])
    str_out = ("0"^m)*str_out
    str_out = str_out[1:length_field]

    return str_out
end
function clean_geo_id(geo_id::String, length_field::Int64)

    str_out = string(geo_id)
    m = maximum([length_field - length(str_out), 0])
    str_out = ("0"^m)*str_out
    str_out = str_out[1:length_field]

    return str_out
end


##  get_state_geodata! checks for Census data and downloads & decompresses it if it is not available
function get_state_geodata!(
        census_state_geo_data::CensusStateGeoDataset,
        dir_out::String,
        overwrite_q::Bool = false,
        unzip_q::Bool = true
    )

    ##  define census-specific file names and remote paths
    url_geozip = census_state_geo_data.url_tigerline_zip
    fn_download = basename(url_geozip)
    fn_download_base = census_state_geo_data.filename_tigerline_base

    # download zip data if necessary; retrieve file path
    fp_return = retrieve_remote_file!(url_geozip, dir_out; overwrite_q = overwrite_q, decompress_q = unzip_q)

    return fp_return
end



