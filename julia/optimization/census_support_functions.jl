using CSV
using DataFrames
using XLSX

##  FUNCTION acs_code_to_string converts integer code number to the 3-digit string needed at the end of a
function acs_code_to_string(int_in::Int64)
    str_out = "00"*string(int_in)
    n = length(str_out)
    return str_out[(n - 2):n]
end


##  FUNCTION base_acs_code gets the demographic-group independent code
function base_acs_code(code_in::String, template_q::Bool = false)
    spl = split(code_in, "_")
    n = length(spl[1])

    comp1 = spl[1]
    tp = tryparse(Int64, string(spl[1][n]))

    #drop the letter if it exists
    if tp === nothing
        comp1 = comp1[1:(n - 1)]
    end

    if template_q
        comp1 = comp1*"LETTER"
    end

    return comp1*"_"*spl[2]
end



##  FUNCTION base_sf1_code GETS THE BASE SF1 CODE FROM A FULL CODE
function base_sf1_code(code_in::String, template_q::Bool = false)

    comp1 = code_in[1:4]
    comp2 = code_in[6:8]

    if template_q
        comp1 = comp1*"LETTER"
    else
        comp1 = comp1*"0"
    end

    return comp1*comp2
end



##  FUNCTION build_acs_field builds fields for acs datasets
function build_acs_field(code::String, codenum::Int64)

    #code piece
    str_2 = ("000"*string(codenum))
    n_2 = length(str_2)
    str_2 = str_2[(n_2 - 2):n_2]

    return code*"_"*str_2
end



##  FUNCTION build_sf1_code CONVERTS TABLE NUMBER AND CODE INTO SF1 FIELD CODE
function build_sf1_code(tab::String, code::Int64)
    #table piece
    str_1 = ("00"*tab)

    if tryparse(Int64, string(tab[length(tab)])) != nothing
        str_1 = str_1*"0"
    end

    n_1 = length(str_1)
    str_1 = str_1[(n_1 - 3):n_1]

    #code piece
    str_2 = ("000"*string(code))
    n_2 = length(str_2)
    str_2 = str_2[(n_2 - 2):n_2]

    return "P"*str_1*str_2
end



##  FUNCTION build_geo_file CONVERTS THE ACS GEOGRAPHY FILE INTO A USEFUL CROSSWALK FROM LOGRECNO TO GEOID10
function build_geo_file(fp_csv::String, fp_header::String)
    #
    if !ispath(fp_csv) | !ispath(fp_header)
        print("\nError: one of '$fp_csv' of '$fp_header' not found. Check the file locations.\n")
    else
        ##  READ IN DATA

        header = XLSX.readxlsx(fp_header)
        header = Array(header["geographytemplate"][:])[1, :]
        df_csv = read_csv(fp_csv, false)

        ##  SETUP DICTIONARY TO RENAME

        dict_rnm = Dict{String, String}()

        fields_ext = []
        for i in range(1, length(header), step = 1)
            if header[i] != "BLANK"
                dict_rnm[names(df_csv)[i]] = header[i]
                fields_ext = [fields_ext; [header[i]]]
            end
        end
        #rename and clean
        rename!(df_csv, dict_rnm)
        df_csv = coalesce.(df_csv[:, fields_ext], "")

        # ADD NEW CODES (GEOID10) AS STRING AND RENAME
        rename!(df_csv, Dict{}("GEOID" => "GEOID10"))
        df_csv = df_csv[:, [:LOGRECNO, :GEOID10, :NAME]]
    end

    return df_csv
end



##  FUNCTION build_geo_vec CONVERTS INPUT ARRAY INTO GEO VEC
function build_geo_vec(str_array_in::Array{Any, 2})
    #
    #  order should be: level, component, "US", state, county, tract, block group
    #

    n_row = size(str_array_in)[1]
    outstr = ["" for x in range(1, n_row, step = 1)]

    widths = [3, 2, 2, 2, 3, 6, 1]

    for k in range(1, n_row, step = 1)
        str_array = Array{Any, 1}(str_array_in[k, :])
        str_array = [str_array[1:2]; ["US"]; str_array[3:length(str_array)]]
        #get length to work with
        n = minimum([length(str_array), length(widths)])
        out = [last(("0"^(widths[i]*Int64(length(str_array[i]) > 0)))*string(str_array[i]), widths[i]) for i in range(1, n, step = 1)]

        outstr[k] = join(out)
    end

    return outstr
end



##  FUNCTION convert_geoid10_to_geo_ca converts from geoid10 (in shapefiles) to geo_ca (for LOGREC)
function convert_geoid10_to_geo_ca(code::String, code_type::String, include_prepend_q = false::Bool)

    n_str = length(code)
    str_prepend = ""

    if code_type == "tract"

        ##  tract actions
        if include_prepend_q
            str_prepend = "14000US"
        end
        str_out = string(str_prepend, code[1:minimum([n_str, 11])])

    elseif code_type == "block_group"

        ##  block group actions
        if include_prepend_q
            str_prepend = "15000US"
        end
        str_out = string(str_prepend, code[1:minimum([n_str, 12])])

    elseif code_type == "block"

        ##  block actions
        str_out = string(str_prepend, code[1:minimum([n_str, 15])])

    else
        str_out = code
        print("Error: code_type '" * string(code_type) * "' not found. ")
    end

    return str_out
end



##  FUNCTION generate_plst_field generates plst headers in PL94
function generate_plst_field(table_num::Int64, field_num::Int64)
    #set appendage
    str_appendage = "000"*string(field_num)
    n_a = length(str_appendage)

    str_prependage = "00"*string(table_num)
    n_p = length(str_prependage)

    str_out = "P" * str_prependage[(n_p - 2):n_p] * str_appendage[(n_a - 3):n_a]

    return str_out
end



##  FUNCTION get_acs_codenum retrieves code number from an ACS code string
function get_acs_codenum(code::String)
    spl = split(code, "_")
    return tryparse(Int64, spl[2])
end



##  FUNCTION to grab demographic group from ACS symbol/string
function get_acs_dem_group(acs_symb::Symbol)
    return SubString(reverse(split(string(acs_symb), "_")[1]), 1, 1)
end
function get_acs_dem_group(acs_symb::String)
    return SubString(reverse(split(acs_symb, "_")[1]), 1, 1)
end



##  FUNCTION get_acs_sequence retrieves acs sequences by combining header and data
function get_acs_sequence(seq_id::Int64, year::Int64 = acs_yr, fields_ext::Array{Symbol, 1} = Array{Symbol, 1}(), input_type::String = "DataFrame")

    #get header
    header = XLSX.readxlsx(joinpath(dir_acs_templates, "seq$(seq_id).xlsx"))
    header = Array(header["e"][:])[1,:]
    sn = ("0000"*string(seq_id))
    sn = sn[(length(sn) - 3):length(sn)]
    #set string name
    fn = "e$(year)5ca" * sn * "000.txt"

    if input_type == "DataFrame"
        #read tab without headers
        tab = read_csv(joinpath(dir_acs_data, fn), false)
        dict_rnm = Dict([x for x in zip(names(tab), header)])
        rename!(tab, dict_rnm)
        #check
        if length(fields_ext) > 0
            #check for fields
            fields_ext_all = intersect(Set(Symbol.(names(tab))), Set(fields_ext))
            #check for fields that were dropped
            for field_drop in setdiff(fields_ext_all, Set(fields_ext))
                print("\tDropping field " * string(field_drop) * "; not found in sequence " * string(seq_id) * ".\n")
            end
            tab = tab[:, [x for x in fields_ext if (x in fields_ext_all)]]
        end
    elseif input_type == "JuliaDB"
        #get csv, reduce based on names
        tab = JuliaDB.loadtable(joinpath(dir_acs_data, fn), header_exists = false, colnames = header)
        if length(fields_ext) > 0
            #check for fields to keep
            fields_ext_all = intersect(Set(colnames(tab)), Set(fields_ext))
            #check for fields that were dropped
            for field_drop in setdiff(fields_ext_all, Set(fields_ext))
                print("\tDropping field " * string(field_drop) * "; not found in sequence " * string(seq_id) * ".\n")
            end
            tab = JuliaDB.select(tab, [Symbol(x) for x in fields_ext if (x in fields_ext_all)])
        end
    end

    return tab
end



##  FUNCTION get_codes READS IN ACS CODES TO CONVERT (DEPENDS ON OTHER FILES)
function get_codes(code_names::Array{String,1}, df_sequence::DataFrame, dict_lrn::Dict{String, Set})
    #
    # get_codes(df_fields_ext_acs[:, :field], df_acs_field_sequence_index, Dict{String, Set}("block_group" => set_filt_logrecno_bg, "tract" => set_filt_logrecno_tract));
    #
    print("\nRetrieving ACS codes.\n")
    #index of rows to keep
    df_acs = DataFrames.filter(x -> (x.field in code_names), df_sequence)
    df_acs = df_acs[:, [:sequence_id, :census_level, :field]]
    #get sequences to read
    vec_seqs = Set(unique(df_acs[:, :sequence_id]))
    vec_seqs = collect(vec_seqs)
    sort!(vec_seqs)
    #map census level to logreconos
    dict_lrn = Dict{String, Set}("block_group" => set_filt_logrecno_bg, "tract" => set_filt_logrecno_tract)
    #introduce dictionary out
    dict_out = Dict{String, DataFrame}()

    for seq in vec_seqs
        print("\tReading sequence "*string(seq)*"...\n")
        #read in the sequence
        df_tmp = get_acs_sequence(seq)

        #get dataframe subset just for this sequence
        df_acs_seq = DataFrames.filter(x -> (x[:sequence_id] == seq), df_acs)
        #initialize dictionary mapping census level to c
        for cl in unique(df_acs_seq[:, :census_level])
            set_update = Set(DataFrames.filter(x -> (x[:census_level] == cl), df_acs_seq)[:, :field])
            set_update = collect(set_update)
            sort!(set_update)
            #pull applicable codes (at applicable level)
            df_cl = DataFrames.filter(x -> x[:LOGRECNO] in dict_lrn[cl], df_tmp)
            df_cl = df_cl[:, ["LOGRECNO"; set_update]]

            if cl in keys(dict_out)
                dict_out[cl] = leftjoin(dict_out[cl], df_cl, on = [:LOGRECNO])
            else
                dict_out[cl] = df_cl
            end
        end
        print("\tSequence "*string(seq)*" done.\n\n")
    end
    #clean names
    for cl in keys(dict_out)
        rename!(dict_out[cl], "LOGRECNO" => ("LOGRECNO_"*uppercase(cl)))
    end
    print("\n\n")

    return dict_out
end



##  FUNCTION FOR PULLING HEADER RECORD BLOCKS FROM GEO DATA
function get_header_record_blocks(fp_read::String)

    ##  RANGES

    #set ranges
    geo_header_ranges = Dict{String, Array}(
        "state" => range(28, 29, step = 1),
        "county" => range(30, 32, step = 1),
        "tract" => range(55, 60, step = 1),
        "block_group" => range(61, 61, step = 1),
        #block is specified in 62-65; however, the first digit is always the block group, so we reduce it to range(63, 65) to create the 15-digit fips code
        "block" => range(63, 65, step = 1),
        "logrecno" => range(19, 25, step = 1)
    )
    #set extraction indicies for fips code
    inds_ext_fips = Array{Int64}[]
    #
    for k in ["state", "county", "tract", "block_group", "block"]
        inds_ext_fips = [inds_ext_fips; geo_header_ranges[k]]
    end

    inds_ext_fips = Array{Int64}(inds_ext_fips)

    #initialize
    data_dict_out = Array{Tuple}([("", "") for x in range(1, 1000000, step = 1)])
    i = 0
    j = 1
    #number of character in block range
    n_char_block = length(geo_header_ranges["block"])

    if ispath(fp_read)
        print("\nStarting to read geoheader file from '" * fp_read * "':\n")
        #open the file and check lines
        open(fp_read) do file_read
            #initialize crosswalk out
            dict_do = []

            str_blank_block = (" "^n_char_block)
            #loop over lines
            for line_read in eachline(file_read)
                #update lines
                if (i > 0) & (i%100000 == 0)
                    print("\n\t$i lines complete.\n\tLength of data_dict_out: $j \n")
                end
                i += 1;

                #check line
                if line_read[geo_header_ranges["block"]] != str_blank_block
                    #add to the output
                    code_fips = line_read[inds_ext_fips]
                    code_lrn = line_read[geo_header_ranges["logrecno"]]
                    code_lrn = tryparse(Int64, code_lrn)
                    #return
                    data_dict_out[j] = (code_lrn, code_fips)
                    j += 1
                end
            end
        end

        return data_dict_out[1:(j - 1)]
    else
        print("\nError: file '" * fp_read * "' not found.\n")
        return nothing
    end
end



##  FUNCTION get_sf1_codes EXTRACTS SF1 TABLE FROM SF1 CODE (only dealing with block-level codes)
function get_sf1_codes(codes::Array{String, 1}, df_code_index::DataFrame, dir_sf::String)

    #get table numbers to read in
    tabs = collect(Set([get_sf1_table_from_code(x) for x in codes]))

    #reduce the code index to only information associated with these codes and reate a simple dictionary
    df_codes = DataFrames.filter(x -> (x[:census_sf1_table_number] in tabs), df_code_index)
    dict_tab_to_nf = build_dict(df_code_index[:, [:census_sf1_table_number, :num_fields]])

    #set of file segments to read
    read_fs = collect(Set(df_codes[:, :sf1_file_segment]))
    sort!(read_fs)

    #initialize the header for each output file
    header_file_prepend = [:FILEID, :STUSAB, :CHARITER, :CIFSN, :LOGRECNO]
    header_ext_all = [:LOGRECNO]

    #boolean to control df merge
    init_df_q = true
    df_out = DataFrame();

    for fs in read_fs

        header_cur = []
        #set file path and notify
        fp_in = joinpath(dir_sf, get_sf1_fs_fn(fs, 2010, "ca"))
        print("\nReading sf1 file segment $(fs) from '$(fp_in)'...\n")

        #read in the data frame
        df_cur = read_csv(fp_in, false)

        #get tables (ordered)
        tabs_in = DataFrames.filter(x -> (x[:sf1_file_segment] == fs), df_code_index)
        tabs_in = Array(tabs_in[:, :census_sf1_table_number])
        #loop over tables
        for ti in tabs_in
            header_cur = [header_cur; [Symbol(build_sf1_code(replace(ti, "P" => "0"), x)) for x in range(1, dict_tab_to_nf[ti], step = 1)]]
        end

        #set fields to extract
        header_ext = [Symbol(x) for x in codes if (Symbol(x) in header_cur)]
        header_ext = [header_ext_all; header_ext]

        #update the header, rename the file, and reduce
        header_cur = [header_file_prepend; header_cur]
        dict_rnm = Dict{String, Symbol}([x for x in zip(names(df_cur), header_cur)])
        rename!(df_cur, dict_rnm)

        df_cur = df_cur[:, header_ext]

        if init_df_q
            print("\nInitializing output dataframe...\n")
            df_out = df_cur
            init_df_q = false
        else
            print("\nMerging into df_out...\n")
            df_out = leftjoin(df_out, df_cur, on = header_ext_all);
        end
    end

    #
    return df_out
end



##  FUNCTION get_sf1_codenum_from_code GETS THE SF1 CODENUM ASSOCIATED WITH A TABLE/CODE
function get_sf1_codenum_from_code(code::String)
    tab = get_sf1_table_from_code(code)
    tab = replace(tab, "P" => "")
    code = split(code, tab)[2]

    code = tryparse(Int64, code)

    if code === nothing
        code = -1
    end

    return code
end



## FUNCTION get_sf1_fs_fn CONVERTS A FILE SEGMENT INTEGER INTO A READABLE CODE
function get_sf1_fs_fn(fs::Int64, year::Int64=2010, state::String="ca")
    return state*(("0"^4)*string(fs))[1:5]*string(year)*".sf1"
end



##  FUNCTION get_sf1_table_from_code GETS THE SF1 TABLE ASSOCIATED WITH A CODE
function get_sf1_table_from_code(code::String)
    tab_out = string(tryparse(Int64, code[2:4]))
    appendage = code[5]

    if string(appendage) != "0"
        tab_out = tab_out*appendage
    end

    return ("P"*tab_out)
end



##  FUNCTION name_var converts integer to named variable symbol
function name_var(var_num::Integer)
    return Symbol("x_$(var_num)")
end


