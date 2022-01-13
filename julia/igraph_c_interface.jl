using DataFrames
using Libdl


##  prepares the sparse adjmat by creating a vertex id and map to vertex names, inferred from edge list
function prepare_sparse_adjmat(sparse_adjmat::DataFrame, field_i::Symbol, field_j::Symbol, field_w::Symbol)

    # verify fields
    fields_req = [field_i, field_j, field_w]
    check_fields!(sparse_adjmat, fields_req)

    # create ids
    sparse_adjmat = unique(sparse_adjmat)
    vertices = sort(collect(union(Set(df_adjmat[:, field_i]), Set(df_adjmat[:, field_j]))))
    n_vertices = length(vertices)
    vertex_ids = Int64.(0:(n_vertices - 1))

    # convert to id
    df_vid = DataFrame(:vertex_name => vertices, :vertex_id => vertex_ids)
    # merge i
    sparse_adjmat = leftjoin(sparse_adjmat, df_vid, on = field_i => :vertex_name)
    rename!(sparse_adjmat, :vertex_id => :vertex_i)
    sparse_adjmat = sparse_adjmat[:, [x for x in names(sparse_adjmat) if Symbol(x) != :vertex_name]]
    # merge j
    sparse_adjmat = leftjoin(sparse_adjmat, df_vid, on = field_j => :vertex_name)
    rename!(sparse_adjmat, :vertex_id => :vertex_j)

    sparse_adjmat = sparse_adjmat[:, [:vertex_i, :vertex_j, field_w]]
    rename!(sparse_adjmat, field_w => :weight)
    sort!(sparse_adjmat, [:vertex_i, :vertex_j])
    sparse_adjmat[:, :edge_id] = Int64.(0:(nrow(sparse_adjmat) - 1))
    select!(sparse_adjmat, [:edge_id, :vertex_i, :vertex_j, :weight])

    return Dict("vertex_id" => df_vid, "sparse_adjmat" => sparse_adjmat)
end

##  re-format the adjacency matrix & weights for c interaction + initialize membership vector
function format_sparse_adjmat_for_c(
        dict_graph::Dict{String, DataFrame},
        key_vid::String = "vertex_id",
        key_sparse_adjmat::String = "sparse_adjmat"
    )

    field_i = :vertex_i
    field_j = :vertex_j
    field_w = :weight
    field_vid = :vertex_id
    field_vnm = :vertex_name

    dict_reqs = Dict{String, Array{Symbol, 1}}(
        key_vid => [field_vnm, field_vid],
        key_sparse_adjmat => [field_i, field_j, field_w]
    )
    # check keys
    keys_req = collect(keys(dict_reqs))
    check_keys!(dict_graph, keys_req)
    # verify fields in each data frame
    for k in collect(keys(dict_reqs))
        check_fields!(dict_graph[k], dict_reqs[k])
    end

    # set up inputs for c
    vec_c_wgt = dict_graph[key_sparse_adjmat][:, :weight]
    vec_c_adj = Float64.(vcat(transpose(hcat(dict_graph[key_sparse_adjmat][:, field_i], dict_graph[key_sparse_adjmat][:, field_j]))...));
    vec_c_mem = Float64.(dict_graph[key_vid][:, field_vid])

    return Dict("adj" => vec_c_adj, "mem" => vec_c_mem, "wgt" => vec_c_wgt)
end



####################################
#   WORK ON COMMUNITY DETECTION    #
####################################

## use generate_c_lib! to compile the c library from scratch
function generate_c_lib!(fp_c_file::String, fp_lib_out::String, dir_igraph_headers::String, dir_igraph_libs::String)

    # check for igraph headers
    if !ispath(dir_igraph_headers)
        error("Path to igraph headers '$(dir_igraph_headers)' not found.")
    end
    # check for igraph libraries
    if !ispath(dir_igraph_libs)
        error("Path to igraph libraries '$(dir_igraph_libs)' not found.")
    end

    # check if the library exists + remove if it does
    fp_lib_out_dylib = "$(fp_lib_out).$(Libdl.dlext)"
    if ispath(fp_lib_out_dylib)
        rm(fp_lib_out_dylib)
    end

    # read in the c code
    c_code_cd = read(fp_c_file, String)

    # compile the c library
    comm = `gcc -fPIC -I$(dir_igraph_headers) -L$(dir_igraph_libs) -ligraph -O3 -msse3 -xc -shared -o $(fp_lib_out_dylib) -`
    open(comm, "w") do f
        print(f, c_code_cd)
    end
end

##  use igraph_leiden to modify the membership vector 'v_member' using c pointers
function igraph_leiden!(
    v_edges::Array{Float64, 1},
    v_weights::Array{Float64, 1},
    v_member::Array{Float64, 1},
    resolution_parameter::Float64,
    beta::Float64,
    n_iterations::Int64,
    max_iterations::Int64,
    fp_igraph_lib::String
)

    # open the library and create a symbolic function link
    lib_comm = Libdl.dlopen(fp_igraph_lib)
    sym_comm = Libdl.dlsym(lib_comm, :call_igraph_community_leiden)

    ccall(
        # use symbolic function pointer
        sym_comm,
        #return type
        Int64,
        #input types to c
        (Ptr{Float64}, Ptr{Float64}, Float64, Float64, Ptr{Float64}, Int64, Int64, Int64, Csize_t),
        #function args
        v_edges, v_weights, resolution_parameter, beta, v_member, length(unique(v_edges)), n_iterations, max_iterations, Int64(length(v_edges)/2)
    )

    # close the open library
    Libdl.dlclose(lib_comm)
end
