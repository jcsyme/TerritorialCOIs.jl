
# get the geo file for the applicable ACS
df_geo_ca = build_geo_file(fp_csv_acs_geodat, fp_xlsx_acs_geodat_header)

#####################################
#    CREATE FILE SEQUENCE INDEX?    #
#####################################

if !ispath(fp_csv_acs_field_sequence_index)

    print("\nNOTE: file $(fp_csv_acs_field_sequence_index) not found. Creating the ACS field index file...\n")

    #get lrns by level
    dict_geoid_strs = Dict{String, String}("tract" => "14000US", "block_group" => "15000US")
    dict_lrns_by_level = Dict{}()

    for k in keys(dict_geoid_strs)
        #set as a string
        k_str = string(dict_geoid_strs[k])
        #get the subset
        dict_lrns_by_level[k] = filter(x -> (occursin(k_str, x[:GEOID10])), df_geo_ca)[:, :LOGRECNO]
    end


    #get sequences to read in
    files_seq = [x for x in readdir(dir_acs_templates) if occursin(".xlsx", x) & (x[1:3] == "seq")]
    sort!(files_seq, by = x -> tryparse(Int64, replace(split(x, ".")[1], "seq" => "")))

    #fields to ignore for the sequence index
    fields_ignore_seq_ind = ["FILEID", "FILETYPE", "STUSAB", "CHARITER", "SEQUENCE", "LOGRECNO"]
    fields_ord_out = [:sequence_id, :census_level, :field, :field_description]

    global init_df_q = true
    df_out = 0

    for fi in files_seq
        #get the sequence id
        seq_id = tryparse(Int64, replace(split(fi, ".")[1], "seq" => ""))

        if seq_id != nothing

            print("\n\nStarting sequence $(seq_id)...\n")
            header = XLSX.readxlsx(joinpath(dir_acs_templates, "seq$(seq_id).xlsx"))
            df_seq_ind = DataFrame(permutedims(header["e"][:]), [:field, :field_description]);
            #rename!(df_seq_ind, Dict([x for x in zip(names(df_seq_ind), ["field", "field_description"])]))
            header = df_seq_ind[:, "field"]
            #drop df out
            df_seq_ind = filter(x -> (!(x[:field] in fields_ignore_seq_ind)), df_seq_ind)
            #info to read in the table
            sn = ("0000"*string(seq_id))
            sn = sn[(length(sn) - 3):length(sn)]
            #set string name
            fn = "e$(acs_yr)5ca" * sn * "000.txt"

            #read tab without headers
            df_dat = read_csv(joinpath(dir_acs_data, fn), false)
            df_dat = coalesce.(df_dat, 0)
            dict_rnm = Dict([x for x in zip(names(df_dat), header)])
            rename!(df_dat, dict_rnm)
            fields_dat = [x for x in names(df_dat) if !(Symbol(x) in fields_ignore_seq_ind)]

            #split into tract and block group
            df_dat_bg = filter(x -> (x[:LOGRECNO] in dict_lrns_by_level["block_group"]), df_dat)

            dict_level = Dict{String, String}()
            #loop over fields
            for fld in fields_dat
                #check the extent of data in the block group file
                if length(Set(df_dat_bg[:, fld])) <= 1
                    dict_level[fld] = "tract"
                else
                    dict_level[fld] = "block_group"
                end
            end

            #
            df_seq_ind[:, :census_level] = [dict_level[x] for x in df_seq_ind[:, "field"]]
            df_seq_ind[:, :sequence_id] = [seq_id for x in df_seq_ind[:, "field"]]
            df_seq_ind = df_seq_ind[:, fields_ord_out]

            print("\nWriting output for sequence $(seq_id) to '$(fp_csv_acs_field_sequence_index)'...")
            if init_df_q
                CSV.write(fp_csv_acs_field_sequence_index, df_seq_ind)
                global init_df_q = false
            else
                CSV.write(fp_csv_acs_field_sequence_index, df_seq_ind, append = !init_df_q)
            end
            print("\nDone.\n\n")
        else
            print("\nFile '$(fi)' not associated with a sequence id. Skipping...\n")
        end
    end

    print("\nFile generation of $(fp_csv_acs_field_sequence_index) complete.\n\n")
end


######################
#    READ IN DATA    #
######################



# read in some data frames
df_attribute_census_sf1_table = read_csv(fp_csv_attribute_census_sf1_table, true)
df_attribute_households = read_csv(fp_csv_attribute_household, true)
df_attribute_demographic = read_csv(fp_csv_attribute_demographic, true)
df_attribute_demographic[:, "block_estimate_multiplier"] = coalesce.(df_attribute_demographic[:, "block_estimate_multiplier"], "NA")
# map ACS demographic suffix to SF1/PL94 demographic suffix
df_ds = unique(filter(x -> (x[1] !== missing), df_attribute_demographic[:, [:acs_dem_suffix, :sf1_dem_suffix]]))
dict_acs_demsuffix_to_sf1_demsuffix = build_dict(df_ds[:, [:acs_dem_suffix, :sf1_dem_suffix]])
dict_sf1_demsuffix_to_acs_demsuffix = build_dict(df_ds[:, [:sf1_dem_suffix, :acs_dem_suffix]])
# read in the variables
df_attribute_variable = read_csv(fp_csv_attribute_variable, true)

# pull in the adjacency matrix
df_adj = read_csv(fp_csv_adjacecy_index, true);
df_fields_ext_acs = read_csv(fp_csv_extraction_fields_acs, true);
df_summing_matrix_demo_id = read_csv(fp_csv_summing_matrix, true)

# get some sf1/acs codemaps
df_codemap_sf1_to_acs = read_csv(fp_csv_codemap_sf1_to_acs, true)
df_codemap_sf1_aggregation = read_csv(fp_csv_codemap_sf1_aggregation, true)
#build dictionary
dict_agg_codes_to_component_codes = Dict{String, Array{String, 1}}()

for code_agg in Set(df_codemap_sf1_aggregation[:, :aggregate_code_sf1])
    vec_agg_codes = filter(x -> (x[:aggregate_code_sf1] == code_agg), df_codemap_sf1_aggregation)[:, :component_code_sf1]
    dict_agg_codes_to_component_codes[code_agg] = vec_agg_codes
end

# get the complete field sequence index table
df_acs_field_sequence_index = read_csv(fp_csv_acs_field_sequence_index, true)
dict_code_acs_to_census_level = build_dict(df_acs_field_sequence_index[:, [:field, :census_level]])
# initialize some crosswalk dictionaries
dict_household_sf1_to_acs = filter(x -> ((x[:code_sf1] !== missing) & (x[:code_acs] !== missing)), df_attribute_households)
dict_household_sf1_to_acs = build_dict(dict_household_sf1_to_acs[:, [:code_sf1, :code_acs]])
# get all codes that are not missing for acs and sf1
codes_hh_sf1 = Array{String, 1}(filter(x -> (x[:code_sf1] !== missing), df_attribute_households)[:, :code_sf1])
codes_hh_acs = Array{String, 1}(filter(x -> (x[:code_acs] !== missing), df_attribute_households)[:, :code_acs])
codes_hh_acs_sumto = Array{String, 1}(filter(x -> (x[:sum_to] !== missing), df_attribute_households)[:, :sum_to])
codes_hh_acs_sumto = string.(vcat(split.(codes_hh_acs_sumto, delim_agg_fields)...))
# add codes that need to be split
codes_hh_acs = collect(union(Set(codes_hh_acs_sumto), Set(codes_hh_acs)))
sort!(codes_hh_acs)
# update the acs extraction table to include household codes
df_fields_ext_acs = filter(x -> (!(x[:field] in codes_hh_acs)), df_fields_ext_acs)
df_append = filter(x -> (x[:field] in codes_hh_acs), df_acs_field_sequence_index)
df_append[:, :class] = ["household" for x in 1:nrow(df_append)];
for col in setdiff(Set(names(df_fields_ext_acs)), Set(names(df_append)))
    df_append[:, col] = [missing for x in 1:nrow(df_append)];
end
# concatenate the dfs to update the field sequence index table
df_fields_ext_acs = vcat(df_fields_ext_acs, df_append[:, names(df_fields_ext_acs)]);



##  BUILD DICTIONARIES FOR GEOGRAPHIC ID LENGTHS

#read and sort
df_attribute_geo_unit = read_csv(fp_csv_attribute_geo_unit, true);
sort!(df_attribute_geo_unit, [:id_component, :id_part])

#initialize dictionaries
dict_pl94_geo_header_ranges = Dict{String, Array}()
dict_geo_field_lengths = Dict{String, Int64}()

#loop over id components to get field sublengths (e.g., state is first 2, county is first 5, etc.) and string positions in geo header dataset for PL94 data
for id_comp in unique(df_attribute_geo_unit[:, "id_component"])

    #get current subset of the dataframe
    df_cur_comp = df_attribute_geo_unit[df_attribute_geo_unit[:, "id_component"] .== id_comp, :]

    sublength = 0
    #build dictionaries
    for i in range(1, nrow(df_cur_comp), step = 1)
        geo_unit = string(df_cur_comp[i, "geo_unit"])
        #get min/max positions
        pos_min = Int(df_cur_comp[i, "pl94_header_position_min"])
        pos_max = Int(df_cur_comp[i, "pl94_header_position_max"])

        #get the length of the field as implied
        sublength += (pos_max - pos_min + 1)

        #update the dictionaries
        dict_pl94_geo_header_ranges[geo_unit] = range(pos_min, pos_max, step = 1)
        dict_geo_field_lengths[(string(id_comp) * "_" * geo_unit)] = sublength
    end
end


##  CLEAN FIELD SEQUENCE INDEX TO DROP ANY CENSUS DOUBLE-SPECIFICATION OF CODES (CHOOSE LOWEST)

print("\nDropping duplicate codes from df_acs_field_sequence_index...")

fields_acs_cutdown = unique(map(y -> length(findall(x -> (x == y), df_acs_field_sequence_index[:, :field])) > 1 ? y : "DEL", unique(df_acs_field_sequence_index[:, :field])))
fields_acs_cutdown = [x for x in fields_acs_cutdown if (x != "DEL")]

# initialize drop as 0
df_acs_field_sequence_index[:, :drop_q] = zeros(nrow(df_acs_field_sequence_index))

initq = true
for fld in fields_acs_cutdown
    w = findall(x -> (x == fld), df_acs_field_sequence_index[:, :field])
    inds = df_acs_field_sequence_index[w, :sequence_id]
    r_min = findall(x -> (x == minimum(inds)), inds)[1]
    
    for r in range(1, length(w), step = 1)
        if r != r_min
            df_acs_field_sequence_index[w[r], :drop_q] = 1
        end
    end
end

#drop the rows
df_acs_field_sequence_index = filter(x -> (x[:drop_q] == 0), df_acs_field_sequence_index)
df_acs_field_sequence_index = df_acs_field_sequence_index[:, [x for x in names(df_acs_field_sequence_index) if (x != "drop_q")]]




##  build a data frame that maps the acs code (by demographic suffix) to the applicable sf1 codes

df_tmp = filter(x -> (x[:census_var] == "age_by_sex_by_race"), df_codemap_sf1_to_acs)

# initialize the vectors for the data frame
basecode_acs = []
basecode_sf1 = []
dss_acs = []
dss_sf1 = []
fields_sf1 = []
fields_acs = []
maintab_sf1 = []
maincode_acs = []
maincodenum_sf1 = []
maincodenum_acs = []

dict_acs_to_sf1_agg_fields = Dict{}()

#
for ds_acs in keys(dict_acs_demsuffix_to_sf1_demsuffix)
    ds_sf1 = dict_acs_demsuffix_to_sf1_demsuffix[ds_acs]

    # some reference pieces
    global dss_acs = [dss_acs; [ds_acs for i in range(1, nrow(df_tmp), step = 1)]]
    global dss_sf1 = [dss_sf1; [ds_sf1 for i in range(1, nrow(df_tmp), step = 1)]]
    global maintab_sf1 = [maintab_sf1; df_tmp[:, :census_sf1_main_table]]
    global maincode_acs = [maincode_acs; df_tmp[:, :census_acs_main_code]]
    global maincodenum_sf1 = [maincodenum_sf1; df_tmp[:, :census_sf1_codenum]]
    global maincodenum_acs = [maincodenum_acs; df_tmp[:, :census_acs_codenum]]

    # setup codes for sf1
    tabs_sf1 = string.(df_tmp[:, :census_sf1_main_table]) .* ds_sf1
    codenums_sf1 = df_tmp[:, :census_sf1_codenum]
    global fields_sf1 = [fields_sf1; map(x -> (build_sf1_code(x[1], x[2])), zip(tabs_sf1, codenums_sf1))]

    # setup codes for acs
    codes_acs = string.(df_tmp[:, :census_acs_main_code]) .* ds_acs
    codenums_acs = df_tmp[:, :census_acs_codenum]
    global fields_acs = [fields_acs; map(x -> (build_acs_field(x[1], x[2])), zip(codes_acs, codenums_acs))]

    #basecode for acs and sf1
    global basecode_acs = [basecode_acs; map(x -> (build_acs_field(x[1], x[2])), zip(string.(df_tmp[:, :census_acs_main_code]), codenums_acs))]
    global basecode_sf1 = [basecode_sf1; map(x -> (build_sf1_code(x[1], x[2])), zip(string.(df_tmp[:, :census_sf1_main_table]), codenums_sf1))]

end

#initialize
df_codemap_aggfields_acs_to_sf1 = DataFrame(
    "basecode_acs" => string.(basecode_acs),
    "basecode_sf1" => string.(basecode_sf1),
    "ds_acs" => dss_acs,
    "ds_sf1" => dss_sf1,
    "census_sf1_main_table" => maintab_sf1,
    "census_acs_main_code" => maincode_acs,
    "census_sf1_codenum" => maincodenum_sf1,
    "census_acs_codenum" => maincodenum_acs,
    "code_acs" => fields_acs, 
    "code_sf1" => fields_sf1
)


#build dictionary
unique_fields_acs = unique(df_codemap_aggfields_acs_to_sf1[:, :code_acs]);
for fld in unique_fields_acs
    dict_acs_to_sf1_agg_fields[fld] = Array{String, 1}(filter(x -> (x[:code_acs] == fld), df_codemap_aggfields_acs_to_sf1)[:, :code_sf1])
end


# add a base code to merge in
df_attribute_variable[:, :basecode_acs] = replace.(df_attribute_variable[:, Symbol("est_comp-acs")], "LETTER" => "")

#add vote age only to the code map
if !("vote_age_only" in names(df_codemap_aggfields_acs_to_sf1))
    df_codemap_aggfields_acs_to_sf1 = leftjoin(df_codemap_aggfields_acs_to_sf1, unique(df_attribute_variable[:, [:vote_age_only, :basecode_acs]]), on = [:basecode_acs])
end



print("\tDone.\n")