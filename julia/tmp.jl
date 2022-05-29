"""
    read_file_to_df_and_write(
        fp_read::String,
        dict_splits::Dict{Symbol, Dict{Symbol, Any}},
        fields_all::Array{Symbol, 1};
        delimiter:: = "|",
        fp_write::String = "",
        overwrite_q::Bool = false
    )

    Read a delimited input file and extract fields that are stored separately.
    Allows for "splits" by type (e.g., string, int, and float) that are read separately and recombined.
    Avoids reading many columns from large datasets.

    - fp_read: path of the file to read and split

    - dict_splits: Dictionary of splits on the input file by type
        Dict(
            :df_key => Dict(
                :column_inds => [i, j,..],
                :fields => [:field_i, :field_j,...], ),
                :array_type => :type_func
        )

    - fields_all: ordered array of fields in the file

    - delimiter: string delimiter used in file fp_read to separate records in a row

    - fp_write: default is blank. If a valid path is provided, the output table will be written to csv

    - overwrite_q:: default is false. Set to true to overwrite an existing CSV if the path fp_write already exists.
"""
function read_file_to_df_and_write(
    fp_read::String,
    dict_splits::Dict{Symbol, Dict{Symbol, Any}},
    fields_all::Array{Symbol, 1};
    delimiter::String = "|",
    fp_write::String = "",
    overwrite_q::Bool = false
)

    ##  RUN CHECKS

    check_path(fp_read, false)
    # some valid types/categories
    keys_required_by_split = [:array_type, :fields]
    dict_valid_array_types = Dict(
        :float => Float64,
        :int => Int64,
        :string => string
    )
    valid_splits = []
    all_fields = []

    for k in keys(dict_splits)
        # check all keys
        if check_keys!(dict_splits[k], keys_required_by_split; throw_error_q = false)
            #
            push_q = true

            # check array type
            if !(dict_splits[k][:array_type] in keys(dict_valid_array_types))
                @error ("Error in read_file_to_df_and_write: array_type '$(dict_splits[k][:array_type])' specified for split '$(k)' not found. Setting to default of string.")
                dict_splits[k][:array_type] = :string
            end

            # check that fields are a subset of all fields (maintain internal consistency)
            push_q = issubset(dict_splits[k][:fields], fields_all) ? push_q : false
            # check that fields are mutually exclusive
            if (length(all_fields) == 0)
                all_fields = dict_splits[k][:fields]
            else
                intsct = intersect(all_fields, dict_splits[k][:fields])
                all_fields = (length(intsct) == 0) ? union(all_fields, dict_splits[k][:fields]) : nothing
                if isa(all_fields, Nothing)
                    mult_fields = print_valid_values(intsct)
                    error("Error in read_file_to_df_and_write: fields $(mult_fields) are specified in multiple splits")
                end
            end

            #update valid splits
            push_q ? push!(valid_splits, k) : nothing

        end
    end
    sort!(valid_splits)


    ##  INITIALIZE VALUES

    n_lines_fn = countlines(fp_read)
    write_csv_q = ispath(fp_write) ? true : false
    fp_write = write_csv_q ? fp_write : tempname()
    # initialize output arrays and column inds
    dict_fields_all = Dict{Symbol, Int64}(zip(fields_all, collect(1:length(fields_all))))
    dict_arrays = Dict{Symbol, Any}([(k, ones(n_lines_fn, length(dict_splits[k][:fields]))) for k in valid_splits])
    dict_column_inds = Dict{Symbol, Array{Int64, 1}}()
    for k in valid_splits
        dict_arrays[k] = dict_valid_array_types[dict_splits[k][:array_type]].(dict_arrays[k])
        dict_column_inds[k] = get.((dict_fields_all, ), dict_splits[k][:fields], 0)
    end


    ##  LOOP OVER ROWS OF INPUT FILE

    df_cur = DataFrame()
    # prep files if writing output - use open dialog even if not writing to avoid crashing
    open(fp_write, "w+") do file_write

        if write_csv_q
            if overwrite_q
                rm(fp_write)
                @info ("Removing '$(fp_write)'...\n")
            end
            # initialize file out and write header
            fields_new_file = join(string.(fields_all), ",")
            write(file_write, fields_new_file*"\n")
        end

        # loop over lines
        i = 1
        for line in eachline(fp_read)
            line_cur = string.(split(line, delimiter))
            for k in valid_splits
                type_map = dict_valid_array_types[dict_splits[k][:array_type]]

                if dict_splits[k][:array_type] == :int
                    dict_arrays[k][i, :] = tryparse.(type_map, line_cur[dict_column_inds[k]])
                else
                    dict_arrays[k][i, :] = type_map.(line_cur[dict_column_inds[k]])
                end

            end

            if write_csv_q
                line_out = replace(line, delimiter => ",")*"\n"
                write(file_write, line_out)
            end

            i += 1
        end

        # build data frame
        df_cur = hcat([DataFrame(dict_arrays[k], dict_splits[k][:fields]) for k in valid_splits]...)

        @info ("\nFile '$(fn)' complete.")
    end

    if !write_csv_q
        rm(fp_write)
    end

    return df_cur
end
