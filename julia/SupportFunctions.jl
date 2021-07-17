using DataFrames
using CSV
using Random

##  FUNCTION build_dict IS USED TO QUICKLY BUILD DICTIONARIES FROM DATAFRAMES
function build_dict(df_in::DataFrame)

    sz = size(df_in)
    n = sz[2]

    if n == 2
        #in two columns, simply map a to b
        dict_out = Dict([x for x in zip(df_in[:, 1], df_in[:, 2])])
    else
        #if there are more than two columns, leading columns are tuples
        fields_key = names(df_in)[1:(n - 1)]
        tups = [tuple(x...) for x in eachrow(Matrix(df_in[:, fields_key]))]
        dict_out = Dict([x for x in zip(tups, df_in[:, names(df_in)[n]])])
    end

    return dict_out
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



##  FUNCTION isin USED TO CHECK SET MEMBERSHIP
# integers
function isin(set::Array{Int64}, subset::Set{Int64})
    return [(x in subset) for x in set]
end
# strings
function isin(set::Array{String}, subset::Set{String})
    return [(x in subset) for x in set]
end



##  FUNCTION printnames USED TO PRINT LONG LISTS QUICKLY
function printnames(list::Array{String})
    for nm in list
        print("$(nm)\n")
    end
end



##  FUNCTION read_csv IS USED TO READ IN CSVs TO DATAFRAMES
function read_csv(path_in::String, header_q::Bool, lim::Int64=-1, names_vec::Array{Symbol, 1} = Array{Symbol, 1}())

    if lim == -1
        #get some data
        df_in = CSV.File(
            path_in,
            delim = ",",
            ignorerepeated = false,
            header = header_q
        ) |> DataFrame
    else
        #get some data
        df_in = CSV.File(
            path_in,
            delim = ",",
            ignorerepeated = false,
            header = header_q;
            limit = lim
        ) |> DataFrame
    end

    if (!header_q & (length(names_vec) == size(df_in)[2]))
        dict_rnm = Dict([x for x in zip(Symbol.(names(df_in)), names_vec)])
        rename!(df_in, dict_rnm)
    end

    return df_in
end



##  FUNCTION FOR TRACKING TIME TO BUILD DB
function track_timer_db(checkpoint::Int64, time_0::Float64)
    print("\n Checkpoint (" * string(checkpoint)* ") complete at about " * string(round(time() - time_0)) * " seconds.\n\n")
end



#############################################################
#    FUNCTIONS FOR SAMPLING AND OPTIMIZATION EXPERIMENTS    #
#############################################################

## FUNCTION get_rand_blocks SELECTS RANDOM BLOCKS (STRATIFIED BY POPULATION) TO USE TO ENFORCE CONSTRAINTS
function get_rand_blocks(vec::Array{Float64, 1}, q_vec::Array{Float64, 1} = [0, 0.25, 0.5, 0.75, 1], prob::Float64 = 0.1, min_num::Int64 = 5)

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
function rand_sample(vec::AbstractArray, n::Int64)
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
