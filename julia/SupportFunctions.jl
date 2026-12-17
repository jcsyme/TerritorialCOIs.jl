#=
module SupportFunctions

# load required modules
using DataFrames
using CSV
using Random
using LazySets
using LinearAlgebra
using Statistics
using XLSX

# export functions and structures
export add_data_frame_fields_from_dict!
export aggregate_df_by_grouping
export aggregate_df_columns_from_dict
export assign_index_fields!
export bound_value
export build_dict
export build_dict_inverse
export check_excel_file
export check_fields!
export check_file_extension
export check_keys!
export check_kwargs
export check_path
export check_trailing_num_field
export check_valid_values!
export choose_extraction_fields
export cos_by_rows
export cycle_vec
export enumerate_non_unique_fields
export export_sub_file_csv
export get_crude_percentiles
export get_excel_as_dict
export get_file_extension
export get_leftjoin_ordered_right_matrix
export get_match_field_from_df_columns
export get_rand_blocks
export get_table
export Graph
export inner_prod_by_row
export merge_multi_dfs
export modify_iterative_df_dictionary!
export pareto_frontier
export parse_config
export print_header
export print_valid_values
export printnames
export rand_sample
export read_csv
export read_file_to_df_and_write
export retrieve_remote_file!
export run_decompress_command
export sort_row_ids
export str_replace
export str_with_linewidth
export track_timer_db
export try_parse_float
export tuple_mean
export write_csv_iterative!
export zip_cols
=#


##########################
###                    ###
###    BUILD MODULE    ###
###                    ###
##########################

##  using a dictionary, add fields to a data frame in place
function add_data_frame_fields_from_dict!(
    df::DataFrame,
    dict_field_vals::Dict{Symbol, Any};
    overwrite_fields::Bool = false
)
    nms = Symbol.(names(df))

    for key in keys(dict_field_vals)
        if !(key in nms) | overwrite_fields
            val = get(dict_field_vals, key, nothing)
            if isa(val, Vector)
                # chceck length
                if length(val) == nrow(df)
                    df[!, key] = val
                else
                    @info("Unable to add key $(key)' to data from in add_data_frame_fields_from_dict! -- the vector associated with the value does not match the length of the data frame.")
                end
            elseif any(isa.((val, ), [Symbol, String, Int64, Float64]))
                df[!, key] .= val
            end
        elseif (key in nms)
            @info("Field '$(key)' found in dictionary in add_data_frame_fields_from_dict!. It will not be overwritten. ")
        end
    end
end


"""
Execute a simple groupby/combination by summation

# Constructs

```
aggregate_df_by_grouping(
    df::DataFrame,
    fields_sum::Vector{Symbol};
    field_append::Union{Symbol, String, Nothing} = nothing
)
```

# Function Arguments

- `df`: data frame to group by and combine.
- `fields_sum`: fields in `df` to sum over.
    * **Note**: All other fields in `df` that are *not* in `fields_sum` are assumed to be grouping fields.

# Keyword Arguments

- `field_append`: appendage to apply to newly combined fields. If nothing, columns are not renamed.
"""
function aggregate_df_by_grouping(
    df::DataFrame,
    fields_sum::Vector{Symbol};
    field_append::Union{Symbol, String, Nothing} = nothing
)
    # prep dictionaries
    dict_rnm = !isa(field_append, Nothing) ? Dict([(x, Symbol("$(x)_$(field_append)")) for x in fields_sum]) : Dict{Symbol, Symbol}()
    dict_agg = Dict([(x, sum) for x in fields_sum])
    fields_group = Symbol.([x for x in names(df) if !(Symbol(x) in fields_sum)])
    # combine and rename
    df_return = combine(
        groupby(df, fields_group),
        dict_agg...;
        renamecols = false
    )
    rename!(df_return, dict_rnm)

    return df_return
end



##  USE A DICTIONARY TO DEFINE SECONDARY SUM COLUMNS
function aggregate_df_columns_from_dict(
    df_in::DataFrame,
    dict_sum_fields::Dict{Symbol, Array{Symbol, 1}};
    force_int_q::Bool = false
)

    # set some fields
    fields_df = Symbol.(names(df_in))
    fields_dat_targ = sort([x for x in keys(dict_sum_fields) if issubset(dict_sum_fields[x], fields_df)])
    fields_dat_source = vcat(get.((dict_sum_fields, ), fields_dat_targ, nothing)...)
    fields_dat_drop = sort(setdiff(collect(keys(dict_sum_fields)), fields_dat_targ))
    fields_index = [x for x in fields_df if !(x in fields_dat_source)]
    # notify if applicable
    (length(fields_dat_drop) > 0) ? @info("Invalid field specifications found in aggregate_df_columns_from_dict: dropping fields $(print_valid_values(fields_dat_drop))") : nothing

    # initialize output components
    df_index = df_in[:, fields_index]
    matrix_sums = zeros(nrow(df_in), length(fields_dat_targ))

    for field in enumerate(fields_dat_targ)
        i, field = field
        fields_sum = dict_sum_fields[field]
        matrix_sums[:, i] = (length(fields_sum) == 1) ? df_in[:, fields_sum[1]] : sum.(eachrow(df_in[:, fields_sum]))
    end

    matrix_sums = force_int_q ? Int64.(round.(matrix_sums)) : matrix_sums
    matrix_sums = DataFrame(matrix_sums, fields_dat_targ)
    matrix_sums = hcat(df_index, matrix_sums)

    return matrix_sums[:, [sort(fields_index); sort(fields_dat_targ)]]
end



"""
Assign index fields to a dataframe (inplace)

# Constructs

```
assign_index_fields!(
    df_modify::DataFrame,
    dict_index_values::Dict{Symbol, Any};
    override_existing_index::Bool = false
)
```


# Function Arguments

- `df_modify`: `DataFrame` to add indices to
- `dict_index_values`: Dictionary mapping a field name to a value


# Keyword Arguments

- `override_existing_index`: Bool indicating whether to override existing index fields in `df_modify`
    * If `false` (default), will leave existing values of an any index field specified as a key in `dict_index_values` in `df_modify`.
    * If `true`, replaces values in any index fields that are found

"""
function assign_index_fields!(
    df_modify::DataFrame,
    dict_index_values::Dict{Symbol, Any};
    override_existing_index::Bool = false
)
    # some field ordering
    fields_ord = Symbol.(names(df_modify))
    fields_ind = sort(collect(keys(dict_index_values)))
    fields_ind_keep = fields_ind

    # loop to assign
    for k in fields_ind
        if !(k in fields_ord) | override_existing_index
            ind_val = get(dict_index_values, k, nothing)
            if isa(ind_val, Array) | isa(ind_val, DataType) | isa(ind_val, Nothing) | isa(ind_val, Set)
                @error("Error in assign_index_fields!: Invalid data type $(typeof(ind_val)) found in dict_index_values key $(k). The index will not be added.")
                pop!(fields_ind_keep, k)
            elseif isa(ind_val, Vector)
                df_modify[!, k] = cycle_vec(ind_val, nrow(df_modify))
            else
                df_modify[!, k] .= ind_val
            end
        end
    end

    select!(df_modify, [fields_ind_keep; fields_ord])
end




"""
Bound values in a vector or array between a maximum or minimum.

Bounds can be specified as:

    * A single tuple (applied to the entire object);
    * An array of tuples of the same shape (applied element wise); or
    * An axis-wise vector of bounds applied to an array.


# Constructs

```
bound_value(
    x::Float64,
    bounds::Tuple{Float64, Float64} = (0.0, 1.0)
)
```

```
bound_value(
    x::Int64,
    bounds::Tuple{Float64, Float64} = (0.0, 1.0)
)
```

```
bound_value(
    array_vals::Array,
    bounds::Tuple{Float64, Float64} = (0.0, 1.0)
)
```

```
bound_value(
    array_vals::Array,
    bounds::Vector{Tuple{Float64, Float64}},
    axis::Int = 1
)
```


# Function Arguments

- `x`, `array_vals`: values to bound
- `bounds`: a tuple of form (min, max) to apply. When using an array and a vector of tuples, the vector of bounds must have the same length as the array's axis (in Vectors, this is the length of the vector)

# Keyword Arguments

- `axis`: `1` to apply to column vectors or `0` to apply to each row
"""
function bound_value(
    x::Float64,
    bounds::Tuple{Float64, Float64} = (0.0, 1.0)
)

    b0 = minimum(bounds)
    b1 = maximum(bounds)

    return minimum([maximum([b0, x]), b1])
end
function bound_value(
    x::Int64,
    bounds::Tuple{Float64, Float64} = (0.0, 1.0)
)
    return Int64(bound_value(Float64(x), bounds))
end
function bound_value(
    array_vals::Array,
    bounds::Tuple{Float64, Float64} = (0.0, 1.0)
)
    return bound_value.(array_vals, (bounds, ))
end
# add method for broadcasting to an array
function bound_value(
    array_vals::Array,
    bounds::Vector{Tuple{Float64, Float64}},
    axis::Int = 1
)

    transpose_q = (axis == 1) & !isa(array_vals, Vector)
    mat_out = transpose_q ? array_vals : transpose(array_vals)

    m, n = size(mat_out)

    if length(bounds) != n
        @error("Bound vec cannot be completed with axis = $(axis). The length of bounds should be $(ncol(mat_out)). Returning original vector.")
        return array_vals
    end

    for i in 1:n
        mat_out[:, i] = bound_value(mat_out[:, i], bounds[i])
    end

    mat_out = transpose_q ? mat_out : transpose(mat_out)

    return mat_out
end


##  FUNCTION build_dict IS USED TO QUICKLY BUILD DICTIONARIES FROM DATAFRAMES
function build_dict(
    df_in::DataFrame;
    type_in::Union{DataType, Nothing} = nothing,
    type_out::Union{DataType, Nothing} = nothing,
    force_array_image_q::Bool = false,
    force_tuple_domain_q::Bool = false
)

    n = size(df_in)[2]
    set_type_in_q = !isa(type_in, Nothing)
    set_type_out_q = !isa(type_out, Nothing)

    # set image and domain
    image = set_type_out_q ? type_out.(df_in[:, n]) : df_in[:, n]
    if (n == 2) & !force_tuple_domain_q
        domain = set_type_in_q ? type_in.(df_in[:, 1]) : df_in[:, 1]
    else
        domain = set_type_in_q ? [tuple((type_in.(x))...) for x in eachrow(Matrix(df_in[:, 1:(n - 1)]))] : [tuple(x...) for x in eachrow(Matrix(df_in[:, 1:(n - 1)]))]
    end

    if (length(Set(domain)) == length(domain)) & !force_array_image_q
        #in two columns, simply map a to b
        dict_out = Dict(zip(domain, image))
    else
        @info("Injection not found in build_dict: mapping multivalued image as lists.")
        dict_out = Dict{eltype(domain), typeof(image)}()
        df_group = DataFrame(:domain => domain, :image => image)
        gb = groupby(df_group, [:domain]);

        for gdf in gb
            key = gdf[1, :domain]
            dict_out[key] = gdf[:, :image]
        end
    end

    return dict_out
end


##  build an inverse dictionary
function build_dict_inverse(dict_in::Dict)
    keys_dict = collect(keys(dict_in))
    vals_dict = collect(values(dict_in))

    if (length(Set(keys_dict)) == length(Set(vals_dict))) & (length(Set(vals_dict)) == length(vals_dict))
        return Dict([(dict_in[x], x) for x in keys_dict])
    else
        @error ("The input dictionary in build_dict_inverse is not injective and does not have an inverse.")
        return nothing
    end
end


##  check that an excel file is valid
function check_excel_file(
    fp::String;
    throw_error::Bool = false
)
    check_val = true
    if !ispath(fp)
        check_val = false
    elseif !(get_file_extension(fp) in [".xlsx"])
        check_val = false
    end

    if throw_error & !check_val
        @error ("Error: no valid excel file found at '$(fp)'")
    end

    return check_val
end


##  functions for checking fields/keys
function check_fields!(data_frame::DataFrame, fields_check::Array{Symbol, 1}; throw_error_q::Bool = true)
    # verify fields
    fields_req = Set(String.(fields_check))

    if !issubset(fields_req, Set(names(data_frame)))
        str_missing_fields = setdiff(fields_req, Set(names(data_frame)))
        str_missing_fields = join("'".*str_missing_fields.*"'", ", ")

        str_error = "Fields $(str_missing_fields) not found. Check the data frame."
        throw_error_q ? error(str_error) : @error (str_error)

        return (throw_error_q ? nothing : false)
    else
        return (throw_error_q ? nothing : true)
    end
end


##  check for the presence of a file extension
function check_file_extension(fn::String, extension::String)
    n = length(extension)
    return (length(fn) >= n) ? (SubString(fn, length(fn) - n + 1, length(fn)) == extension) : false
end


##  check to ensure keys are present in the dictionary
function check_keys!(
    dict::Dict,
    keys_check::Array{String, 1},
    string_notify::String = "Keys ##MISSINGHERE## not found. Check the dictionary.";
    throw_error_q::Bool = true
)
    # verify fields
    keys_req = Set(String.(keys_check))
    keys_avail = Set(String.(collect(keys(dict))))

    if !issubset(keys_req, keys_avail)
        str_missing_keys = setdiff(keys_req, keys_avail)
        str_missing_keys = join("'".*str_missing_keys.*"'", ", ")
        str_info = (replace(string_notify, "##MISSINGHERE##" => str_missing_keys))

        if !throw_error_q
            @info str_info
            return false
        else
            error(str_info)
        end
    else
        return true
    end
end


function check_keys!(
    dict::Dict,
    keys_check::Vector,
    string_notify::String = "Keys ##MISSINGHERE## not found. Check the dictionary.";
    override_type_mismatch::Bool = false,
    throw_error_q::Bool = true
)
    # check types
    type_dict = eltype(keys(dict))
    type_keys = eltype(keys_check)

    if type_dict != type_keys
        if override_type_mismatch
            # verify fields
            keys_req = Set(String.(keys_check))
            keys_avail = Set(String.(collect(keys(dict))))

        elseif !throw_error_q
            @info("Type mistmatch found in check_keys!().")
            return false
        else
            error("Type mistmatch found in check_keys!().")
        end
    else
        keys_req = Set(keys_check)
        keys_avail = Set(collect(keys(dict)))
    end


    if !issubset(keys_req, keys_avail)
        str_missing_keys = setdiff(keys_req, keys_avail)
        str_missing_keys = join("'".*str_missing_keys.*"'", ", ")
        str_info = (replace(string_notify, "##MISSINGHERE##" => str_missing_keys))

        if !throw_error_q
            @info str_info
            return false
        else
            error(str_info)
        end
    else
        return true
    end
end


##  check whether or not the keyword arguments are properly specified
function check_kwargs(func::Function; kwargs...)

    all_kwargs = Symbol.(vcat(Base.kwarg_decl.(methods(func))...))
    dict_kwargs_out = Dict()

    for kwarg in keys(kwargs)
        if kwarg in all_kwargs
            dict_kwargs_out[kwarg] = kwargs[kwarg]
        end
    end

    dict_kwargs_out
end


##  use check_path to return a path if it exists and throw an error otherwise; optional 'create_directory_q' can be used to create a directory
function check_path(path::String, create_directory_q::Bool; throw_error_q = false)
    if ispath(path)
        return path
    else
        if create_directory_q & !occursin(".", basename(path))
            try
                mkdir(path)
                @info("Created directory '$(path)'\n")
                return path
            catch
                @error("Creation of directory '$(path)' failed. Check for invalid characters.")
                return ""
            end
        else
            msg_error = "Path '$(path)' not found."
            throw_error_q ? error(msg_error) : @error(msg_error)
            return ""
        end
    end
end


##  FUNCTION check_trailing_num_field checks if the end of a field (split by "_") is numeric; allows for the return of that number
function check_trailing_num_field(field::String, return_val::String = "query", field_delim::String = "_")
    nv = split(field, field_delim)

        tp = nothing
    if length(nv) > 1
        tp = tryparse(Int64, nv[length(nv)])
        rv_bool = (tp !== nothing)
    else
        rv_bool = false
    end

    if return_val == "query"
        return rv_bool
    elseif return_val == "num"
        return tp
    end
end


##  check whether or not a value or set of values are valid
"""
Check whether or not a value or set of values are valid

# Constructs

```
check_valid_values!(
    values::Array{String, 1},
    valid_values::Array{String, 1};
    func_str::String = "",
    throw_error_q = true
)
```

# Function Arguments
- `values`: values to check for validity (array of strings or symbols)
- `valid_values`: each element of `values` should be in `valid_values`. If not,
    returns a bool or throws and error (default)

# Keyword Arguments
- `func_str`: optional specification of function name to pass from which
    `check_valid_values!()` was called. Used in error reporting
- `throw_error_q`: throw an error? If `false`, returns a bool
"""
function check_valid_values!(
    values::Array{String, 1},
    valid_values::Array{String, 1};
    func_str::String = "",
    throw_error_q = true
)
    if !issubset(values, valid_values)
        vals_invalid = print_valid_values(setdiff(values, valid_values))
        vals_valid = print_valid_values(valid_values)
        if length(func_str) > 0
            func_str = (func_str[1] != " ") ? " "*func_str : func_str
        end

        str_error ="Error in function$(func_str): invalid values $(vals_invalid) found. Valid values are $(vals_valid)"

        if throw_error_q
            error(str_error)
        else
            @error (str_error)
            return false
        end
    else
        return true
    end
end

# some dispatches
function check_valid_values!(values::Array{Symbol, 1}, valid_values::Array{Symbol, 1}; kwargs...)
    return check_valid_values!(string.(values), string.(valid_values); kwargs...)
end
# allow a single value
function check_valid_values!(value::String, valid_values::Array{String, 1}; kwargs...)
    return check_valid_values!([value], valid_values; kwargs...)
end
function check_valid_values!(value::Symbol, valid_values::Array{Symbol, 1}; kwargs...)
    return check_valid_values!([value], valid_values; kwargs...)
end


#  choose fields based on defaults and all
function choose_extraction_fields(
    fields_extract::Array{Symbol, 1},
    fields_default::Array{Symbol, 1};
    fields_all::Array{Symbol, 1} = Array{Symbol, 1}()
)
    if length(fields_all) > 0
        # intersect with all
        fields_extract = [x for x in fields_extract if x in fields_all]
        fields_default = [x for x in fields_default if x in fields_all]
        # check defaults
        fields_default = (length(fields_default) == 0) ? fields_all : fields_default
    end

    fields_extract = (length(fields_extract) == 0) ? fields_default : fields_extract

    return fields_extract
end
# multiple dispatche
function choose_extraction_fields(
    fields_extract::Array{String, 1},
    fields_default::Array{String, 1};
    fields_all::Array{String, 1} = Array{String, 1}()
)
    return choose_extraction_fields(Symbol.(fields_extract), Symbol.(fields_default); fields_all = Symbol.(fields_all))
end



"""
For each row _i_ in matrices m1 and m2, calculate \$\\cos\\theta_i\$, or the angle between m1[i, :] and m2[i, :]

# Constructs

```
cos_by_rows(
    m1::Matrix,
    m2::Matrix
)
```

# Function Arguments

- `m_1` and `m_2`: input matrices to use to calculate angle between row vectors

"""
function cos_by_rows(
    m_1::Matrix,
    m_2::Matrix
)

    @time wt = bound_value(
        dot.(eachrow(m_1), eachrow(m_2))./(norm.(eachrow(m_1)) .* norm.(eachrow(m_2))),
        (0.0, 1.0)
    )

    return wt
end



"""
Cycle vector `vec_to_cycle` to met length `target_length`

```
cycle_vec(
    vec_to_cycle::Vector,
    target_length::Int64
)
```
"""
function cycle_vec(
    vec_to_cycle::Vector,
    target_length::Int64
)
    n_v = length(vec_to_cycle)

    if target_length < 0
        return vec_to_cycle
    elseif target_length == 0
        return typeof(vec_to_cycle)()
    elseif n_v >= target_length
        return vec_to_cycle[1:target_length]
    else
        base_repeats = Int64(ceil(target_length/n_v))
        return repeat(vec_to_cycle, base_repeats)[1:target_length]
    end
end



# convet non-unique fields to unique by appending an integer index
function enumerate_non_unique_fields(fields::Array{String, 1})
    # get all headers
    all_fields = collect(Set(fields))
    dict_field_to_count = Dict([(y, count(x -> (x == y), fields)) for y in all_fields])
    fields_to_rename = [x for x in keys(dict_field_to_count) if get(dict_field_to_count, x, 0) > 1]

    # initialize output and loop over non-unique fields to rename
    fields_out = fields
    for field in fields_to_rename
        # get index and loop to replace
        inds = findall(x -> (x == field), fields)
        for i in 1:length(inds)
            fields_out[inds[i]] = "$(field)_$(i)"
        end
    end

    return fields_out
end
# Symbol dispatch
function enumerate_non_unique_fields(fields::Array{Symbol, 1})
    return enumerate_non_unique_fields(string.(fields))
end
# Any dispatch
function enumerate_non_unique_fields(fields::Array{Any, 1})
    return enumerate_non_unique_fields(string.(fields))
end


##  FUNCTION FOR EXPORTING A SUBSET OF A DATAFRAME AND CONVERTING IT TO A TAR GZ
function export_sub_file_csv(df_in::DataFrame, fields_save::Array{String, 1}, fp_csv_exp::String, conv_gz_q::Bool = true, rm_csv_q::Bool = false)

    print("\n\n###    Exporting drop fields to '$(fp_csv_exp)'... \n")

    #export unused data to CSV
    CSV.write(fp_csv_exp, df_in[:, fields_save])
    print("\n###    Export complete. ")

    if conv_gz_q
        print("Creating compressed file...\n")
        fp_targz_exp = replace(fp_csv_exp, ".csv" => ".tar.gz")
        fn_targz_exp = basename(fp_targz_exp)

        #remove existing tar.gz
        if ispath(fp_targz_exp)
            rm(fp_targz_exp)
        end

        #build tar.gz file
        dir_cur_tmp = pwd()
        comm_tgz = `tar -cvzf "$(fn_targz_exp)" "$(basename(fp_csv_exp))"`
        cd(dirname(fp_csv_exp))
        run(comm_tgz)
        cd(dir_cur_tmp)

        print("\n###    Compressed file complete.")

        if rm_csv_q
            print(" Removing CSV...\n")
            #remove the csv
            rm(fp_csv_exp)
        end

        print("\n###    Done.\n\n")
    end
end



##  calculate crude percentiles
function get_crude_percentiles(vec::Array{Float64, 1})

    # add an id, sort values in ascending order
    df_sort = DataFrame(:id => 1:length(vec), :vals => vec)
    sort!(df_sort, [:vals])
    df_sort[!, :percentile] = (1:length(vec))/length(vec)
    sort!(df_sort, [:id])

    return df_sort[:, :percentile]
end
##   dispatch to arrays
function get_crude_percentiles(array::Array{Float64, 2}; axis = 0)

    sz = size(array)
    array_out = zeros(sz)

    if axis == 0
        for i in 1:sz[1]
            array_out[i, :] = get_crude_percentiles(array[i, :])
        end
    elseif axis == 1
        for i in 1:sz[2]
            array_out[:, i] = get_crude_percentiles(array[:, i])
        end
    else
        @error("Invalid axis specification '$(axis)' in get_crude_percentiles: valid speecifications are 0 and 1.")
    end

    return array_out
end
# integer specification
function get_crude_percentiles(vec::Array{Int64, 1})
    return get_crude_percentiles(Float64.(vec))
end
function get_crude_percentiles(array::Array{Int64, 2}; kwargs...)
    return get_crude_percentiles(Float64.(array); kwargs...)
end



"""
Read an excel file as a dictionary

# Constructs


# Function Arguments


# Keyword Arguments

"""
function get_excel_as_dict(
    fp::String;
    throw_error::Bool = false
)::Union{Dict{String, DataFrame}, Nothing}

    valid_q = check_excel_file(fp; throw_error = throw_error)

    # open connection
    excel_file = XLSX.readxlsx(fp)

    if valid_q
        sheets =  excel_file.workbook.sheets
        dict_return = Dict{String, DataFrame}()
        sheet = ""
        for sheet in sheets
            sheet_name = sheet.name
            try
                dict_return[sheet_name] = XLSX.gettable(sheet) |> DataFrame
            catch
                # read array and undergo different checks
                sheet_array = XLSX.gettable(sheet)
                fields_new = string.(sheet_array[1, :])

                # fix duplicate fields
                if length(fields_new) != length(Set(fields_new))
                    @info ("non-unique fields found in sheet $(sheet) of workbook '$(fp)'. Appending index to fields.")
                    fields_new = enumerate_non_unique_fields(fields_new)
                end

                ## PLACEHOLDER other fixes

                # return dataframe
                dict_return[sheet_name] = (size(sheet_array)[1] > 1) ? DataFrame(
                    sheet_array[2:end, :], Symbol.(fields_new)
                    ) : DataFrame(
                    zeros(0, length(fields_new)), fields_new
                )
            end
        end

        return dict_return
    else
        return nothing
    end
end



##  get a file extension
function get_file_extension(path_in::String)
    ext = split(basename(path_in), ".")[end]
    out = (ext == basename(path_in)) ? nothing : (".$(ext)")
    return out
end



"""
# Information

Retrieve matrix of variables from `df_right` that is ordered to `df_left`. This approach can be used to speed up calculations using large datasets that require equivalent dataframe row ordering. Returns a tuple of the form:

(`matrix`, `dict_vars_to_index`)

where:
    * `matrix` is a 2-D Array containing values ordered to match join fields in `df_left`
    * `dict_vars_to_index` is a dictionary mapping data fields from `df_right` (non-join columns) to column indices in `matrix`

If no shared fields are found between `df_left` and `df_right`, returns nothing.

# Constructs

```
get_leftjoin_ordered_right_matrix(
    df_left::DataFrame,
    df_right::DataFrame;
    coalesce_value::Union{Real, Int64, Float64} = 0,
    internal_index_field::Symbol = :ROWIND,
    type_out::DataType = Int64
)
```

# Function Argumnets

- `df_left`: left DataFrame to join `df_right` to
- `df_right`: right DataFrame to join to `df_left`

# Keyword Arguments

- `coalesce_value`: value to fill any missing elements in the final matrix
- `internal_index_field`: temporary row index usd to identify row indices after merging `df_right` to `df_left`
- `type_out`: DataType to try to coerce output matrix to. Default is Int64. If fails,
"""
function get_leftjoin_ordered_right_matrix(
    df_left::DataFrame,
    df_right::DataFrame;
    coalesce_value::Union{Real, Int64, Float64} = 0,
    internal_index_field::Symbol = :ROWIND,
    type_out::DataType = Int64
)
    t0 = time()
    # setup fields and check for merge fields
    fields_left = Symbol.(names(df_left))
    fields_right = Symbol.(names(df_right))
    fields_merge = intersect(fields_left, fields_right)
    if length(fields_merge) == 0
        @info("No shared fields found in get_leftjoin_ordered_matrix: ensure shared fields to merge on are present.")
        return nothing
    end
    # prep output dictionary
    fields_data_right = [x for x in fields_right if !(x in fields_merge)]
    dict_vars_to_index = Dict{Symbol, Int64}([(x, y) for (y, x) in enumerate(fields_data_right)])

    # get indexing and merge
    df_right_index = copy(df_right[:, fields_merge])
    df_right_index[!, internal_index_field] = collect(1:nrow(df_right_index));
    df_left_w_index = leftjoin(df_left, df_right_index, on = fields_merge)

    # convert to matrix
    sel = Vector{Int64}(df_left_w_index[:, internal_index_field])
    try
        m = Matrix{type_out}(coalesce(df_right, 0))
    catch
        m = Matrix(coalesce(df_right, 0))
    end
    # get row indices to keep and update indices in new matrix
    inds_keep = [i for (i, x) in enumerate(fields_right) if !(x in fields_merge)]
    fields_keep = fields_right[inds_keep]
    dict_vars_to_index = Dict{Symbol, Int64}([(x, i) for (i, x) in enumerate(fields_keep)])
    m = m[sel, inds_keep]

    return (m, dict_vars_to_index)
end



##  get a field in a dataframe that matches a regular expression
"""
Get a field in a dataframe that matches a regular expression. Returns a tuple of the form:

(match.match, match.capture)

# Constructs

```
get_match_field_from_df_columns(
    df::DataFrame,
    regex::Regex
)
```

# Function Arguments

- `df`: input data frame with columns to match
- `regex`: regular expression to use for matching
"""
function get_match_field_from_df_columns(
    df::DataFrame,
    regex::Regex
)
    nms = names(df)
    m = match.((regex, ), nms)
    m = m[isa.(m, RegexMatch)][1]

    return m.match, m.captures[1]
end



##  define some functions for retrieving tables
function get_table(mode::String, fp_csv::String, query::String)

    # switch between csv/sql quickly with the "mode"
    if mode == "csv"
        # assume that the header is available
        df_in = read_csv(fp_csv, true)
    elseif mode == "sql"
        # placeholder for integration with sql
        df_in = DataFrame()
    else
        error("Mode $(mode) not found for get_table. Check to ensure it is specified as 'csv' or 'sql'.")
    end

    return df_in
end


##  inner product where each row of an array is a vector
function inner_prod_by_row(mat_1::Array{Float64, 2}, mat_2::Array{Float64, 2})
    return sum.(eachrow(mat_1.*mat_2))
end
function inner_prod_by_row(mat_1::Array{Int64, 2}, mat_2::Array{Int64, 2})
    return sum.(eachrow(mat_1.*mat_2))
end

##  merge a list of dataframes
function merge_multi_dfs(
    dfs_to_merge::Array{DataFrame, 1},
    fields_merge_all::Array{Symbol, 1} = Array{Symbol, 1}();
    drop_repeat_fields_q::Bool = true,
    coalesce_val::Union{Real, Nothing, Missing} = 0
)
    # fields_merge_hierarchical = [geodata.key_geo, Symbol(dict_graph_vertex_key)]
    valid_merge_keys = print_valid_values(fields_merge_all)
    #
    if length(dfs_to_merge) == 0
        return []
    end

    # initialize and check for loop
    df_out = dfs_to_merge[1]
    if length(dfs_to_merge) > 1

        dfs_to_merge = dfs_to_merge[2:end]

        for df in enumerate(dfs_to_merge)
            # reduce vars -- up index i to reflect position in inoput
            i, df = df
            i += 1

            if isa(df, DataFrame)
                # get current fields and those that are shared
                nms_cur = Symbol.(names(df))
                nms_out = Symbol.(names(df_out))
                nms_shared = intersect(nms_cur,  nms_out)
                fields_valid_merge = (length(fields_merge_all) > 0) ? fields_merge_all : nms_shared

                if length(intersect(nms_cur, fields_valid_merge)) > 0
                    # prepare fields for merge
                    fields_drop = setdiff(nms_shared, fields_valid_merge)
                    (length(fields_drop) > 0) ? @info("Dropping fields $(print_valid_values(fields_drop)) from axusiliary DataFrame at position $i: the fields already exist in df_sim.") : nothing
                    df_merge = drop_repeat_fields_q ? select(df, Not(fields_drop)) : df

                    # merge in data frame
                    df_out = leftjoin(df_out, df_merge, on = fields_valid_merge, makeunique = !drop_repeat_fields_q)
                    df_out = isa(coalesce_val, Real) ? coalesce.(df_out, coalesce_val) : df_out
                else
                    @error("Invalid DataFrame specification in merge_multi_dfs: No valid merge keys found. Skipping merge of auxiliary data frame at position $i. \n\tValid merge keys are : $(valid_merge_keys)\n.")
                end
            else
                @error("Invalid DataFrame specification in merge_multi_dfs: type '$(typeof(df))' is not a DataFrame. Skipping merge of auxiliary data frame at position $i.")
            end
        end
    end

    return df_out
end



"""
Manage a dictionary of iterative DataFrames using a key and the data frame to add.
    * If `key` is not present as a key in `dictionary`, then a vector of dataframes is initialized, repeating the base `DataFrame`
    * If `key` is present as a key in `dictionary`, then the dataframe at position `iterator` is overwritten with the current `DataFrame` `df_iterator`

# Constructs

```
modify_iterative_df_dictionary!(
    key::Symbol,
    dictionary::Dict{Symbol, Union{Vector{DataFrame}, DataFrame}},
    df_iterator::DataFrame,
    iteration::Int64,
    number_iterations::Int64;
    collapse_on_extra_iter::Bool = true
)
```


# Function Argumemnts

- `key`: key in the dictionary associated with `DataFrame` `df_iterator`
- `dictionary`: dictionary to modify
- `df_iterator`: `DataFrame` at current iteration
- `iteration`: current iteration
- `number_iterations`: total number of iterations


# Keyword Argumemnts

- `collapse_on_extra_iter`: If `iteration > number_iterations`, collapse the vector of `DataFrame` objects using `vcat`?
"""
function modify_iterative_df_dictionary!(
    key::Symbol,
    dictionary::Dict{Symbol, Union{Vector{DataFrame}, DataFrame}},
    df_iterator::Union{DataFrame, Nothing},
    iteration::Int64,
    number_iterations::Int64;
    collapse_on_extra_iter::Bool = true
)
    if (iteration <= 0) | (number_iterations <= 0)
        return nothing
    end

    if (iteration <= number_iterations) & !isa(df_iterator, Nothing)
        if !(key in keys(dictionary))
            @info("Initializing output $(key) DataFrame...")
            dictionary[key] = Vector{DataFrame}([df_iterator for x in 1:number_iterations])
        elseif length(dictionary[key]) == number_iterations
            dictionary[key][iteration] = df_iterator
        else
            @info("In modify_iterative_df_dictionary!: $(key) found to have invalid length. Repeating key $(key)...")
            v = dictionary[key]
            dictionary[key] = repeat(v, Int64(ceil(number_iterations/length(v))))[1:number_iterations]
            dictionary[key][iteration] = df_iterator
        end
    elseif collapse_on_extra_iter & (key in keys(dictionary))
        # collapse in this case
        if isa(dictionary[key], Vector{DataFrame})
            dictionary[key] = vcat(dictionary[key]...)
        elseif isa(dictionar[key], Nothing)
            pop!(dictionary, key)
        end
    end
end



"""
Get the Pareto frontier for a two-dimensional space from two vectors or a matrix
    ([x y]'; i.e., x and y are column vectors)

# Constructs

```
pareto_frontier(
    x::Vector{Float64},
    y::Vector{Float64};
    objective_orientation::Symbol = :maximize
)::Union{Matrix{Float64}, Nothing}
```

```
pareto_frontier(
    matrix::Matrix{Float64};
    kwargs...
)::Union{Matrix{Float64}, Nothing}
```

# Function Arguments

- `x`: vector in dimension 1
- `y`: vector in dimension 2
- `mat`: matrix with column vectors


# Keyword Arguments

- `objective_orientation`: the objective that is to be optimized; valid options
    are (where \$Z \\in \\mathbb{R}^n\$ is the set of points entered):
    * `:maximize`: find the frontier where a point \$p\$ is
        dominated if \$\\exists z \\in Z\\setminus\\{p\\} : p_i < z_i \\forall 1 \\leq i \\leq n\$
    * `:minimize`: find the frontier where a point \$p\$ is
        dominated if \$\\exists z \\in Z\\setminus\\{p\\} : p_i > z_i \\forall 1 \\leq i \\leq n\$
- `return_type`:
    * `:matrix`: returns a columnar-vector matrix of points in the Pareto
        frontier
    * `:index`: returns the vector indices of the poinrts on the frontier
"""
function pareto_frontier(
    x::Vector{Float64},
    y::Vector{Float64};
    objective_orientation::Symbol = :maximize,
    return_type::Symbol = :matrix
)::Union{Matrix{Float64}, Vector{Int64}, Nothing}

    scalar = (objective_orientation == :minimize) ? -1 : 1

    # get the convex hull, then search for pareto non-dominated points
    vector_pts_zipped = zip(scalar*x, scalar*y)
    hull = convex_hull(collect.(vector_pts_zipped))
    mat_hull = collect(transpose(hcat(hull...)))
    n_hull = length(hull)

    # initialize points to check as dominators
    pts_explore = collect(1:n_hull)

    i = 1

    while (length(pts_explore) > 0) & (i <= n_hull)

        vec = hull[i]

        pts_search = pts_explore[pts_explore .!= i]
        dominated = count(
            z -> ((z[1] > vec[1]) & (z[2] > vec[2])),
            hull[pts_explore]
        ) > 0

        dominated ? setdiff!(pts_explore, [i]) : nothing
        i += 1
    end

    if return_type == :matrix
        return_val = collect(transpose(hcat(hull[pts_explore]...)))
    elseif return_type == :index
        vector_pts_hull = [tuple(z...) for z in hull[pts_explore]]
        return_val = findall(z -> (z in vector_pts_hull), collect(vector_pts_zipped))
    else
        return_val = nothing
    end

    return return_val
end

function pareto_frontier(
    matrix::Matrix{Float64};
    kwargs...
)::Union{Matrix{Float64}, Vector{Int64}, Nothing}
    return pareto_frontier(matrix[:, 1], matrix[:, 2]; kwargs...)
end



## use parse_config to read a configuration file and return a dictionary
function parse_config(fp_config::String)

    if ispath(fp_config)
        # read lines from the file
        file_read = open(fp_config, "r")
        lines = readlines(file_read)
        close(file_read)

        # initialize the output dictionary
        dict_out = Dict{String, Any}()
        for i in 1:length(lines)
            line = lines[i]
            if length(line) > 0
                # check conditions
                if string(line[1]) != "#"
                    # drop comments
                    line = split(line, "#")[1]
                    # next, split on colon
                    line = split(line, ":")
                    key = strip(string(line[1]))
                    value = strip(string(line[2]))

                    # split on commas and convert to vector
                    value = split(value, ",")
                    # check first value
                    if tryparse(Float64, value[1]) != nothing
                        # convert to numeric
                        value = tryparse.(Float64, value)
                        value = filter(x -> (x != nothing), value)
                        # check for integer conversion
                        if round.(value) == value
                            value = Int64.(value)
                        end
                    else
                        # convert to character and return
                        value = string.(strip.(value))
                    end

                    # remove arrays and convert to boolean if applicable
                    if length(value) == 1
                        value = value[1]
                        if lowercase(string(value)) in ["false", "true"]
                            value = (lowercase(string(value)) == "true")
                        end
                    end

                    dict_out[key] = value
                end

            end
        end

        return dict_out
    else
        print("\nFile $(fp_config) not found. Please check for the configuration file.")
        return(-1)
    end
end



##  FUNCTION FOR PRINTING NICE HEADERS
function print_header(str_in::String)
    nchar = length(str_in)
    char_div = "#"

    n_space = 4
    n_buffer = 3

    buffer = char_div^n_buffer
    spacer = " "^n_space

    bridge = char_div^(nchar + 2*(n_space + n_buffer))
    river = buffer*(" "^(nchar + 2*n_space))*buffer
    txt = buffer*spacer*str_in*spacer*buffer

    div = "\n"*join([bridge, river, txt, river, bridge], "\n")*"\n"

    print(div)
end


##  FUNCTION printnames USED TO PRINT LONG LISTS QUICKLY
function printnames(list::Array{String})
    for nm in list
        print("$(nm)\n")
    end
end


##  print_valid_values can be used to print a list of values into a string
function print_valid_values(array::Array{String, 1})
    str_final = (length(array) > 2) ? ", and " : " and "
    str_valid = join("'".*(string.(array)).*"'", ", ", str_final)
    return str_valid
end
function print_valid_values(array::Array{Int64, 1})
    str_final = (length(array) > 2) ? ", and " : " and "
    str_valid = join("'".*(string.(array)).*"'", ", ", str_final)
    return str_valid
end
function print_valid_values(array::Array{Symbol, 1})
    str_final = (length(array) > 2) ? ", and " : " and "
    str_valid = join("'".*(string.(array)).*"'", ", ", str_final)
    return str_valid
end



##  FUNCTION read_csv IS USED TO READ IN CSVs TO DATAFRAMES
function read_csv(
    path_in::String,
    header_q::Bool,
    lim::Int64=-1,
    names_vec::Array{Symbol, 1} = Array{Symbol, 1}(),
    delimiter::String = ",";
    dtypes::Union{Dict{Symbol, DataType}, Nothing} = nothing,
)

    if lim == -1
        #get some data
        df_in = CSV.File(
            path_in,
            delim = delimiter,
            ignorerepeated = false,
            header = header_q,
            types = dtypes
        ) |> DataFrame
    else
        #get some data
        df_in = CSV.File(
            path_in,
            delim = delimiter,
            ignorerepeated = false,
            header = header_q;
            limit = lim,
            types = dtypes
        ) |> DataFrame
    end

    if (!header_q & (length(names_vec) == size(df_in)[2]))
        dict_rnm = Dict([x for x in zip(Symbol.(names(df_in)), names_vec)])
        rename!(df_in, dict_rnm)
    end

    return df_in
end


##  read files/add headers, extract fields, and write to a csv if specified
"""
Read a delimited input file and extract fields that are stored separately.
Allows for "splits" by type (e.g., string, int, and float) that are read separately and recombined.
Avoids reading many columns from large datasets.

# Constructs

```
read_file_to_df_and_write(
    fp_read::String,
    dict_splits::Dict{Symbol, Dict{Symbol, Any}},
    fields_all::Array{Symbol, 1};
    delimiter:: = "|",
    fp_write::String = "",
    overwrite_q::Bool = false
)
```

# Function Arguments

- `fp_read`: path of the file to read and split
- `dict_splits`: Dictionary of splits on the input file by type
    ```
    Dict(
        :df_key => Dict(
            :column_inds => [i, j,..],
            :fields => [:field_i, :field_j,...], ),
            :array_type => :type_func
    )
    ```
- `fields_all`: ordered array of fields in the file


# Keyword Arguments

- `delimiter`: string delimiter used in file fp_read to separate records in a row
- `fp_write`: default is blank. If a valid path is provided, the output table will be written to csv
- `overwrite_q`:: default is false. Set to true to overwrite an existing CSV if the path fp_write already exists.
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
                all_fields = (length(intsct) == 0) ? Base.union(all_fields, dict_splits[k][:fields]) : nothing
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
    write_csv_q = ispath(fp_write)
    fp_write = write_csv_q ? fp_write : tempname()
    # initialize output arrays and column inds
    dict_fields_all = Dict{Symbol, Int64}(zip(fields_all, collect(1:length(fields_all))))
    dict_arrays = Dict{Symbol, Any}([(k, zeros(n_lines_fn, length(dict_splits[k][:fields]))) for k in valid_splits])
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
                if dict_splits[k][:array_type] in [:int, :float]
                    # default to 0
                    line_parsed = replace(tryparse.(type_map, line_cur[dict_column_inds[k]]), nothing => type_map(0))
                     dict_arrays[k][i, :] = line_parsed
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

        @info ("\nRead/split/write of '$(basename(fp_read))' complete.")
    end

    if !write_csv_q
        rm(fp_write)
    end

    return df_cur
end


##  download and unzip data
"""
    retrieve_remote_file!(
        url_retrieve::String,
        dir_out::String;
        overwrite_q::Bool = false,
        decompress_q::Bool = true,
        mkpath_output_q::Bool = true
    )

    Download a remote file to a target directory and decompress if relevant

    - url_retrieve: url or ftp of a file to download

    - dir_out: directory to download to (or where the file is stored)

    - overwrite_q: if the file or directory exists, overwrite it (re-download)

    - decompress_q: *if* the file is a compressed file (zip or tar.gz), decompress it

    - mkpath_output_q: bool, make dir_out if the directory does not exist

"""
function retrieve_remote_file!(
    url_retrieve::String,
    dir_out::String;
    overwrite_q::Bool = false,
    decompress_q::Bool = true,
    mkpath_output_q::Bool = true
)

    # get file names from url
    fn_download = basename(url_retrieve)
    fn_download_base = replace(fn_download, get_file_extension(fn_download) => "")
    # check extensions - extensions defined in exts_compressed must be defined as funcs in run_decompress_command()
    compressed_q = false
    ext_compressed = ""
    exts_compressed = ["zip", "tar.gz"]
    i = 1
    while (!compressed_q) & (i <= length(exts_compressed))
        ext = exts_compressed[i]

        if check_file_extension(fn_download, ext)
            compressed_q = true
            ext_compressed = ext
            fn_download_base = replace(fn_download, ".$(ext)" => "")
        end

        i += 1
    end

    # initialize the download query; if overwriting, we download. If not, check to see if it needs to be downloaded
    download_q = overwrite_q
    check_file_download_q = true
    fp_check_download = joinpath(dir_out, fn_download)
    fp_check_basename = joinpath(dir_out, fn_download_base)

    # check output path
    if !ispath(dir_out)
        if mkpath_output_q
            mkpath(dir_out)
        else
            @error ("Directory '$(dir_out)' not found. Set mkpath_output_q = true to create this directory.")
        end
    end

    ##  temporarily change working directory, download the file, then unzip it
    dir_cur = pwd()
    cd(dir_out)

    # if the unzipped directory exists and we are overwriting, remove it
    if ispath(fp_check_basename) & !overwrite_q
        @info "Directory '$(fp_check_basename)' found. It will not be overwritten.\n"
        check_file_download_q = false
    end

    # check the zipfile
    if check_file_download_q
        if ispath(fp_check_download)
            # if overwriting, remove and re-download (download_q is initialized as overwrite_q, so if not overwriting, download_q = False)
            if overwrite_q
                @info "File '$(fp_check_download)' found. Overwriting is set to true, so it will be removed and re-downloaded.\n"
                rm(fp_check_download, recursive = true)
            end
        else
            @info "File '$(fp_check_download)' not found. It will be downloaded."
            download_q = true
        end
    end

    # download the file if need be
    if download_q
        try
            @info "Downloading data from '$(url_retrieve)'"
            run(`curl -O $(url_retrieve)`)
            @info "Downloaded '$(fn_download)' from '$(url_retrieve)'.\n"
        catch
            cd(dir_cur)
            error("Download of $(url_retrieve) failed.")
        end
    end

    # unzip if required (will occur if the unzipped file was not found or needs to be overwritten)
    if ispath(fn_download)
        if check_file_download_q & compressed_q & decompress_q
            @info "Decompressing '$(fn_download)' into '$(fp_check_basename)'...\n"
            run_decompress_command(fn_download, fn_download_base, ext_compressed)
            #run(`unzip $(fn_download) -d $(fn_download_base)`)
            @info "Done.\n"
        end
    else
        cd(dir_cur)
        @error ("There was an error with curl in downloading '$(fn_download)': File '$(fn_download)' not found in '$(dir_out)'.")
    end

    # change back to previous directory
    cd(dir_cur)

    # return file path if successfully decompressed (base); otherwise, full path
    fn_return = (check_file_download_q & compressed_q & decompress_q) ? fn_download_base : fn_download
    return joinpath(dir_out, fn_return)
end


##  decompression command
"""
    run_decompress_command(fp_decompress::String, dir_out::String, func::String)

    Decompress a file based on zip or tar.gz (add others as well)

    - fp_decompress: name of file to decompress using function func

    - dir_out: output directory to unzip to

    - func: 'zip' or 'tar.gz'

"""
function run_decompress_command(fp_decompress::String, dir_out::String, func::String)

    # check function input
    valid_funcs = ["zip", "tar.gz"]
    if !(func in valid_funcs)
        str_vf = print_valid_values(valid_funcs)
        error("Invalid func '$(func)' specified in format_unzip_command: valid values are $(str_vf)")
    end

    # run output function
    try
        if func == "zip"
            decompress = run(`unzip $(fp_decompress) -d $(dir_out)`)
        elseif func == "tar.gz"
            ENV["COPYFILE_DISABLE"] = 1
            decompress = run(`tar -xvzf $(fp_decompress) -C $(dir_out)`)
        end

        return decompress

    catch
        error("Problem decompressing file '$(fp_decompress)' using function '$(func)'.")
    end
end


##  FUNCTION FOR TRACKING TIME TO BUILD DB
function track_timer_db(checkpoint::Int64, time_0::Float64)
    print("\n Checkpoint (" * string(checkpoint)* ") complete at about " * string(round(time() - time_0)) * " seconds.\n\n")
end


##  using a list of tuples, get the mean tuple
function tuple_mean(vec_tups::Array)
    return mean.(eachrow(hcat(collect.(vec_tups)...)))
end


##  use try_parse_float to attempt to parse objects into a float; use multiple dispatch to avoid conditionals
function try_parse_float(x::String)
    tp = tryparse(Float64, x)
    if tp == nothing
        return missing
    else
        return tp
    end
end
function try_parse_float(x::Real)
    return Float64(x)
end
function try_parse_float(x::Missing)
    return missing
end



"""
Write a dataframe to a CSV file within an iterator

# Constructs

```
write_csv_iterative!(
    df_write::DataFrame,
    fp_write::String;
    header::Union{Vector{Symbol}, Nothing} = nothing,
    kwargs...
)
```

# Function Arguments

- `df_write`: DataFrame to write to CSV
- `fp_write`: Path of CSV file to write to


# Keywork Arguments

- `header`: vector of names passed to `df_write` to ensure proper ordering of output columns. If `nothing`, write as-is.
- `kwargs...`::


# Example

```

fp_out = "/Users/username/PATHTOFILE/out.csv"
header_iterate = nothing

for i in 1:n_iter
    df_write = func(i)

    header_iterate = write_csv_iterative!(
        df_write,
        fp_out;
        header = header_iterate
    )
end
```

"""
function write_csv_iterative!(
    df_write::DataFrame,
    fp_write::String;
    header::Union{Vector{Symbol}, Nothing} = nothing,
    kwargs...
)
    if !ispath(fp_write)
        header = isa(header, Nothing) ? Symbol.(names(df_write)) : header
        CSV.write(fp_write, df_write[:, header]; append = false, kwargs...)
    else
        header = isa(header, Nothing) ? Symbol.(names(read_csv(fp_wrte, lim = 1))) : header
        CSV.write(fp_write, df_write[:, header]; append = true, kwargs...)
    end

    return header
end



# use zip_cols to zip columns of a data frame or matrix together for iteration
function zip_cols(mat::DataFrame)
    return zip([mat[:, i] for i in 1:size(mat)[2]]...)
end
function zip_cols(mat::Matrix)
    return zip([mat[:, i] for i in 1:size(mat)[2]]...)
end



#############################################################
#    FUNCTIONS FOR SAMPLING AND OPTIMIZATION EXPERIMENTS    #
#############################################################

## FUNCTION get_rand_blocks SELECTS RANDOM BLOCKS (STRATIFIED BY POPULATION) TO USE TO ENFORCE CONSTRAINTS
function get_rand_blocks(
    vec::Array{Float64, 1},
    q_vec::Array{Float64, 1} = [0, 0.25, 0.5, 0.75, 1],
    prob::Float64 = 0.1,
    min_num::Int64 = 5
)

    # get the quantiles for "stratification"
    q = reverse(quantile(vec, sort(q_vec)))
    #add upper limit to ensure sampling is clean
    q[1] = q[1] + 1
    n_q = length(q) - 1

    # set the number of samples
    n = Int64(minimum([maximum([min_num, prob*length(vec)]), length(vec)]))

    n_per = Int64(floor(n/n_q))
    n_extra = n%n_q

    samp_out = Array{Int64, 1}(zeros(n))

    ind = 1

    for i in range(1, n_q, step = 1)
        if i <= n_extra
            n_samp = n_per + 1
        else
            n_samp = n_per
        end


        samp_space = findall(x -> (x < q[i]) & (x >= q[i + 1]), vec)
        samp_sub = rand_sample(samp_space, n_samp)

        samp_out[ind:(ind + n_samp - 1)] = samp_sub

        ind = ind + n_samp
    end

    return samp_out
end



##  FUNCTION rand_sample GENERATES A RANDOM SUBSAMPLE OF vec OF LENGTH n
function rand_sample(
    vec::AbstractArray,
    n::Int64
)
    i = 1

    m = minimum([n, length(vec)])
    vec_out = Array{Any, 1}(zeros(m))

    while i <= m
        vec_out[i] = Random.rand(vec, 1)[1]
        vec = [x for x in vec if x != vec_out[i]]
        i += 1
    end

    return vec_out
end



##  sort row ids
function sort_row_ids(
    df_to_sort::DataFrame,
    fields_id::Array{Symbol, 1}
)

    # check id fields
    check_fields!(df_to_sort, fields_id)
    fields_in = Symbol.(names(df_to_sort))

    # cut data frame in two and sort fields, then re-concatenate
    df_sort_ids = copy(df_to_sort[:, fields_id])
    df_sort_ids = map(x -> sort(x), eachrow(Matrix(df_sort_ids)))
    df_sort_ids = DataFrame(permutedims(hcat(df_sort_ids...)), fields_id)

    df_to_sort = hcat(select(df_to_sort, Not(fields_id)), df_sort_ids)

    return df_to_sort[:, fields_in]

end



##  replace substrings using a dictionary
function str_replace(
    str_in::String,
    dict_repl::Dict{String, String}
)
    str_out = str_in
    for k in keys(dict_repl)
        str_out = replace(str_out, k => dict_repl[k])
    end

    return str_out
end


"""
Add line breaks (\\n) to string ``str_in`` to adhere to line width 
    ``max_width``. Will not break words.
"""
function str_with_linewidth(
    str_in::String, 
    max_width::Int64
)::String
    
    string_iter = str_in
    strings_whitespace = [" ", "\t"]
    
    string_new = Vector{String}()
    
    ind = 1
    space_cur = 0
    space_last = 0

    while length(string_iter) > 0
        last_q = (ind == length(string_iter))
        whitespace_q = (string_iter[ind:ind] in strings_whitespace) 
        
        if whitespace_q | last_q
            if whitespace_q
                space_last = (space_last == 0) ? ind : space_cur
                space_cur = ind
            end

            if (ind >= max_width) | last_q
                space_choose = (ind > max_width) ? (
                    (space_last == 0) ? ind + 1 : space_last
                ) : (
                    last_q ? ind + 1 : space_cur
                )

                push!(string_new, string_iter[1:(space_choose - 1)])
                string_iter = (space_choose < length(string_iter)) ? string_iter[(space_choose + 1):end] : ""

                ind = 1
                space_cur = 0
                space_last = 0
            end
        end

        ind += 1
    end

    return join(string_new, "\n")
end




"""# Summary

Build the adjacency matrix ``Q \\in \\mathbb{R}^{m x m} (m = |V|)`` 
    for a graph, where ``P_{ij} = 1`` means that vertex ``i`` and ``j`` share
    an edge.


# Constructs


##  Function Arguments


##  Keyword Arguments
"""
function build_matrix_adjacency(
    df_edges::DataFrame,
    n_v::Int64,
    field_i::Symbol,
    field_j::Symbol,
)
    # some shortcuts
    #df_edges = graph.edges
    #field_edge_id = graph.field_edge_id
    #field_i = graph.field_vertex_i
    #field_j = graph.field_vertex_j
    #field_vertex = graph.field_vertex_name

    # unwrap
    df_stacked = unique(
        vcat(
            df_edges[:, [field_i, field_j]],
            rename(
                df_edges[:, [field_j, field_i]],
                field_j => field_i,
                field_i => field_j,
            ),
        )
    )

    mat = sparse(
        df_stacked[:, field_i] .+ 1,
        df_stacked[:, field_j] .+ 1,
        ones(Float64, size(df_stacked)[1]),
        n_v,
        n_v,
    )

    return mat
end



"""# Summary

Build the incidence matrix ``P \\in \\mathbb{R}^{m x n} (m = |V|, n = |E|)`` 
    for a graph, where ``P_{ij} = 1`` means that edge ``j`` touches vertex ``i``. Note,
    the graph MUST be undirected.


# Constructs


##  Function Arguments


##  Keyword Arguments
"""
function build_matrix_indidence(
    df_edges::DataFrame,
    n_e::Int64,
    n_v::Int64,
    field_edge_id::Symbol,
    field_i::Symbol,
    field_j::Symbol,
    field_vertex::Symbol,
)
    # some shortcuts
    #df_edges = graph.edges
    #field_edge_id = graph.field_edge_id
    #field_i = graph.field_vertex_i
    #field_j = graph.field_vertex_j
    #field_vertex = graph.field_vertex_name

    # unwrap
    df_unwrapped = unique(
        vcat(
            rename(
                df_edges[:, [field_i, field_edge_id]],
                field_i => field_vertex,
            ),
            rename(
                df_edges[:, [field_j, field_edge_id]],
                field_j => field_vertex,
            ),
        )
    )

    mat = sparse(
        df_unwrapped[:, field_vertex] .+ 1,
        df_unwrapped[:, field_edge_id] .+ 1,
        ones(Float64, size(df_unwrapped)[1]),
        n_v,
        n_e,
    )

    return mat
end



########################
###                  ###
###    STRUCTURES    ###
###                  ###
########################


"""
Create a Graph structure G(V, E) for use in other calculations

# Structure

# Arguments

# Information

"""
struct SFGraph
    vertices::DataFrame
    edges::DataFrame
    dims::Tuple
    field_edge_id::Symbol
    field_edge_weight::Symbol
    field_vertex_i::Symbol
    field_vertex_id::Symbol
    field_vertex_j::Symbol
    field_vertex_name::Symbol
    matrix_adjacency::SparseMatrixCSC
    matrix_incidence::SparseMatrixCSC
    get_edge_weights::Function
    validate_edge_weights::Function

    function SFGraph(
        vertices::DataFrame,
        edges::DataFrame;
        field_edge_id::Symbol = :edge_id,
        field_edge_weight::Symbol = :weight,
        field_vertex_i::Symbol = :vertex_i,
        field_vertex_id::Symbol = :vertex_id,
        field_vertex_j::Symbol = :vertex_j,
        field_vertex_name::Symbol = :vertex_name,
    )
        # check specification
        check_fields!(edges, [field_edge_id, field_vertex_i, field_vertex_j, field_edge_weight])
        check_fields!(vertices, [field_vertex_id, field_vertex_name])

        # set basic variables
        dims = (nrow(vertices), nrow(edges))

        # format edge weights for output
        function validate_edge_weights(
            weights::Union{Vector{Float64}, Vector{Int64}};
            missing_method::Symbol = :ones
        )

            if (length(weights) >= dims[2])
                out = weights[1:dims[2]]
            else
                if missing_method in [:ones, :zeros]
                    out = (missing_method == :ones) ? ones(dims[2]) : zeros(dims[2])
                    out[1:length(weights)] = weights
                elseif missing_method == :cycle
                    out = cycle_vec(weights, dims[2])
                end
            end

            return out
        end

        # get edge weights
        function get_edge_weights()
            return edges[:, field_edge_weight]
        end


        ##  BUILD SPARSE MATRICES

        matrix_adjacency = build_matrix_adjacency(
            edges,
            dims[1],
            field_vertex_i,
            field_vertex_j,
        )

        matrix_incidence = build_matrix_indidence(
            edges,
            dims[2],
            dims[1],
            field_edge_id,
            field_vertex_i,
            field_vertex_j,
            field_vertex_name,
        )


        # structure return
        return new(
            vertices,
            edges,
            dims,
            field_edge_id,
            field_edge_weight,
            field_vertex_i,
            field_vertex_id,
            field_vertex_j,
            field_vertex_name,
            matrix_adjacency,
            matrix_incidence,
            get_edge_weights,
            validate_edge_weights
        )
    end
end


# end
