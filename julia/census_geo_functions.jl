##  start with structures
struct CensusStateGeoDataset

    state_abv::String
    census_year::Int64
    geo_level::String
    df_census_reference::DataFrame
    state_fips::String
    state_name::String
    geo_key::Symbol
    geo_key_by_year::Symbol
    tiger_line_base_filename::String
    dict_geo_repl::Dict{String, String}
    adjmat_filename::String

    function CensusStateGeoDataset(state_abv::String, census_year::Int64, geo_level::String, df_census_reference::DataFrame)
        # retrieve data to validate the dataset and set field names
        dict_geo_repl = Dict{String, String}("block" => "tabblock", "tract" => "tract", "block_group" => "bg")

        field_abv = :STUSAB
        field_name = :STATE_NAME
        field_fips = :STATE

        # verify data frame
        fields_check = [field_abv, field_name, field_fips]
        if !issubset(fields_check, Symbol.(names(df_census_reference)))
            fields_missing = setdiff(Symbol.(names(df_census_reference)), fields_check)
            fields_missing = join("'".*String.(fields_missing).*"'", ", ")
            error("Missing fields in df_census_reference: fields $(fields_missing) not found.")
        end

        # do some validity checks
        state_abv = (state_abv in df_census_reference[:, field_abv]) ? state_abv : error("Invalid state '$(state_abv)': state not found.")
        census_year = ((census_year > 2000) & (census_year%10 == 0)) ? census_year : error("Invalid Census year $(census_year): the year should be congruent to 0 modulo 10.")
        if !(geo_level in keys(dict_geo_repl))
            str_valid = join("'".*collect(keys(dict_geo_repl)).*"'", ", ", ", or ")
            error("Invalid geo_level '$(geo_level)': acceptable Census geo_level values are $(str_valid).")
        end

        # filter and get some properties
        df_census_reference = filter(x -> (x[field_abv] == state_abv), df_census_reference)
        state_fips = clean_geo_id(df_census_reference[1, field_fips], 2)
        state_name = string(df_census_reference[1, field_name])
        tiger_line_base_filename = "tl_$(census_year)_$(state_fips)_$(dict_geo_repl[geo_level])$(census_year - 2000)"
        adjmat_filename = "adjmat-$(tiger_line_base_filename).csv"

        geo_key = :GEOID
        geo_key_by_year = Symbol("$(geo_key)$(census_year - 2000)")

        return new(state_abv, census_year, geo_level, df_census_reference, state_fips, state_name, geo_key, geo_key_by_year, tiger_line_base_filename, dict_geo_repl, adjmat_filename)
    end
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
    fn_download_base = census_state_geo_data.tiger_line_base_filename
    fn_download = census_state_geo_data.tiger_line_base_filename*".zip"
    fp_remote = "https://www2.census.gov/geo/tiger/TIGER$(census_state_geo_data.census_year)PL/STATE/$(census_state_geo_data.state_fips)_$(replace(uppercase(census_state_geo_data.state_name), " " => "_"))/$(census_state_geo_data.state_fips)/$(fn_download)"

    ##  change working directory, download the file, then unzip it
    dir_cur = pwd()
    cd(dir_out)
    # initialize the download query; if overwriting, we download. If not, we check to see if it needs to be downloaded
    download_q = overwrite_q
    check_zip_q = true
    fp_check_unzipped = joinpath(dir_out, fn_download_base)
    fp_check_zipped = joinpath(dir_out, fn_download)
    # if the unzipped directory exists and we are overwriting, remove it
    if ispath(fp_check_unzipped)
        if overwrite_q
            print("Directory '$(fp_check_unzipped)' found. Overwriting is set to true, so it will be removed. The zip will be re-downloaded from the Census.\n")
            rm(fp_check_unzipped, recursive = true)
        else
            print("Directory '$(fp_check_unzipped)' found. It will not be overwritten.\n")
            check_zip_q = false
        end
    end
    # do we need to check for a zipfile?
    if check_zip_q
        if ispath(fp_check_zipped)
            # if overwriting, remove and re-download
            if overwrite_q
                print("File '$(fp_check_zipped)' found. Overwriting is set to true, so it will be removed and re-downloaded from the Census.\n")
                rm(fp_check_zipped)
            else
                download_q = false
            end
        else
            print("File '$(fp_check_zipped)' not found. It will be downloaded.")
            download_q = true
        end
    end
    # download the zip if need be
    if download_q
        print("Downloading '$(fn_download)' from '$(fp_remote)'...\n")
        run(`curl -O $(fp_remote)`)
        print("Done.\n")
    end
    # unzip if required (will occur if the unzipped file was not found or needs to be overwritten)
    if ispath(fn_download)
        if check_zip_q & unzip_q
            print("Unzipping '$(fn_download)' into '$(fp_check_unzipped)'...\n")
            run(`unzip $(fn_download) -d $(fn_download_base)`)
            print("Done.\n")
        end
    else
        error("There was an error with curl in downloading '$(fn_download)': File '$(fn_download)' not found in '$(dir_out)'.")
        return 1
    end
    # change back to previous directory
    cd(dir_cur)

    # set return path (return zip if unzipping is turned off)
    fp_return = joinpath(dir_out, fn_download_base)
    if !ispath(fp_return)
        fp_return = joinpath(dir_out, fn_download_base)
    end

    return fp_return
end
