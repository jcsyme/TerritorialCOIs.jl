
module iGraphCInterfaces

# load required modules
using DataFrames
using Libdl
using SparseArrays
# local modules
using SupportFunctions

# export functions and structures
export format_sparse_adjmat_for_c
export igraph_leiden!
export igraph_leiden
export iGraphCLib


##########################
###                    ###
###    BUILD MODULE    ###
###                    ###
##########################

##
"""
Reformat a weighted graph adjacency matrix & weights for c interaction + initialize membership vector

# Constructs

# Function Arguments

- `graph`: Graph object that includes vertices and edges
- `vec_weights`: Optional vector of weights to format;
    * If `nothing` (default), uses weights contained in `graph.get_edge_weights()`
    * Otherwise, weights are validated using `graph.validate_edge_weights()`

"""
function format_sparse_adjmat_for_c(
    graph::Graph,
    vec_weights::Union{Vector{Float64}, Vector{Int64}, Nothing} = nothing
)

    # set up inputs for c
    vec_c_wgt = isa(vec_weights, Nothing) ? graph.get_edge_weights() : graph.validate_edge_weights(vec_weights)
    vec_c_adj = Float64.(vcat(transpose(hcat(graph.edges[:, graph.field_vertex_i], graph.edges[:, graph.field_vertex_j]))...));
    vec_c_mem = Float64.(graph.vertices[:, graph.field_vertex_id])

    return Dict(:adj => vec_c_adj, :mem => vec_c_mem, :wgt => vec_c_wgt)
end

"""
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
"""


##  create a c library structure
struct iGraphCLib

    dir_bin::String
    dir_igraph_headers::String # "/usr/local/Cellar/igraph/0.9.5/include/igraph"
    dir_igraph_libs::String # "/usr/local/lib"
    fn_c_lib::String
    check_lib!::Function
    fp_igraph_lib_c::String
    fp_lib_igraph_leiden::String
    fp_lib_igraph_leiden_dylib::String
    generate_c_lib!::Function

    function iGraphCLib(
        dir_bin::String,
        dir_igraph_headers::String,
        dir_igraph_libs::String,
        fn_c_lib::String = "igraph_lib.c"
    )

        ##  FUNCTION INITIALIZATION

        # function to check the library
        function check_lib!(dir_bin::String, fn_lib::String)

            # check for location
            dir_bin = check_path(dir_bin, false; throw_error_q = true)
            fp_bin = check_path(joinpath(dir_bin, fn_lib), false; throw_error_q = true)

            # check leiden
            fp_igraph_lib_c = joinpath(dir_bin, fn_lib)
            fp_lib_igraph_leiden = joinpath(dir_bin, "igraph_leiden")
            fp_lib_igraph_leiden_dylib = "$(fp_lib_igraph_leiden).$(Libdl.dlext)"
            if !ispath(fp_lib_igraph_leiden_dylib)
                generate_c_lib!(fp_igraph_lib_c, fp_lib_igraph_leiden, dir_igraph_headers, dir_igraph_libs)
            end

            return fp_igraph_lib_c, fp_lib_igraph_leiden, fp_lib_igraph_leiden_dylib
        end


        ## use generate_c_lib! to compile the c library from scratch
        function generate_c_lib!(
            fp_c_file::String,
            fp_lib_out::String,
            dir_igraph_headers::String,
            dir_igraph_libs::String
        )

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


        ##  RUN CHECKS
        fp_igraph_lib_c, fp_lib_igraph_leiden, fp_lib_igraph_leiden_dylib = check_lib!(dir_bin, fn_c_lib)

        return new(
            dir_bin,
            dir_igraph_headers,
            dir_igraph_libs,
            fn_c_lib,
            check_lib!,
            fp_igraph_lib_c,
            fp_lib_igraph_leiden,
            fp_lib_igraph_leiden_dylib,
            generate_c_lib!
        )
    end
end




####################################
#   WORK ON COMMUNITY DETECTION    #
####################################



"""
Use the igraph C library to run the Leiden community detection algorithm (undirected). Modifies the membership vector 'v_member' using C pointers.

# Constructs

**NOTE**:`igraph_leiden!` operates on an existing membership vector `v_member`, while `igraph_leiden` returns a membership vector derived from graph `graph`.

```
igraph_leiden!(
    v_edges::Array{Float64, 1},
    v_weights::Array{Float64, 1},
    v_member::Array{Float64, 1},
    resolution_parameter::Float64,
    beta::Float64,
    igraph_c_lib::iGraphCLib;
    n_iterations::Int64 = -1
    max_iterations::Int64 = 20
)
```

```
igraph_leiden(
    graph::Graph,
    resolution_parameter::Float64,
    beta::Float64,
    igraph_c_lib::iGraphCLib;
    v_weights::Union{Array{Float64, 1}, Nothing} = nothing
    kwargs...
)
```

# Function Arguments

- `v_edges`: Float64 vector of of edges by vertex pairs (length 2n, where n = number of edges). (e_11, e_12, e_21, e_22, .... ,  e_n1, e_n2) where e_ij is part j of edge i
- `v_weights`: Float64 vector of weights for edges. length = n
- `v_member`: Float64 vector of membership. Default is 0:(n - 1). This vector is modified in place by the igraph algorithm.
- `resolution_parameter`: Float64 resolution parameter (< 1). Lower resolution means fewer, larger communities.
- `beta`: Float64 randomness parameter. Suggested default is 0.01 (Traag et al. 2019)
- `igraph_c_lib`: `iGraphCLib` C library object, which contains location of igraph library containing the Leiden algorithm.


# Keyword Arguments

- `max_iterations`: Maximum number of iterations of allow. Default is 20.
- `n_iterations`: Number of iterations to run
    * -1 indicates to run until convergence or a maximum number of iterations is hit
    * Bounded by `max_iterations`
- `kwargs...`: Passed to `igraph_leiden!`

"""
function igraph_leiden!(
    v_edges::Array{Float64, 1},
    v_weights::Array{Float64, 1},
    v_member::Array{Float64, 1},
    resolution_parameter::Float64,
    beta::Float64,
    igraph_c_lib::iGraphCLib;
    n_iterations::Int64 = -1,
    max_iterations::Int64 = 20
)

    # open the library and create a symbolic function link
    lib_comm = Libdl.dlopen(igraph_c_lib.fp_lib_igraph_leiden_dylib)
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


"""
Use the igraph C library to run the Leiden community detection algorithm (undirected)

# Constructs

```
igraph_leiden!(
    v_edges::Array{Float64, 1},
    v_weights::Array{Float64, 1},
    v_member::Array{Float64, 1},
    resolution_parameter::Float64,
    beta::Float64,
    igraph_c_lib::iGraphCLib;
    n_iterations::Int64 = -1
    max_iterations::Int64 = 20
)
```

```
igraph_leiden(
    graph::Graph,
    resolution_parameter::Float64,
    beta::Float64,
    igraph_c_lib::iGraphCLib;
    vec_weights::Union{Array{Float64, 1}, Nothing} = nothing,
    kwargs...
)
```

# Function Arguments

- `graph`: `Graph` object used to set `v_edges`, `v_weights`, and `v_member` in `igraph_leiden!`
- `resolution_parameter`: Float64 resolution parameter (< 1). Lower resolution means fewer, larger communities.
- `beta`: Float64 randomness parameter. Suggested default is 0.01 (Traag et al. 2019)
- `igraph_c_lib`: `iGraphCLib` C library object, which contains location of igraph library containing the Leiden algorithm.


# Keyword Arguments

- `vec_weights`: vector
    * If `nothing`, uses default edge weights derived from `graph.get_edge_weights()`

**NOTE**: The following keyword arguments are passed to `igraph_leiden!` via `kwargs...`

- `max_iterations`: Maximum number of iterations of allow. Default is 20.
- `n_iterations`: Number of iterations to run
    * -1 indicates to run until convergence or a maximum number of iterations is hit
    * Bounded by `max_iterations`

"""
function igraph_leiden(
    graph::Graph,
    resolution_parameter::Float64,
    beta::Float64,
    igraph_c_lib::iGraphCLib;
    vec_weights::Union{Array{Float64, 1}, Nothing} = nothing,
    kwargs...
)
    dict_c_inputs = format_sparse_adjmat_for_c(graph, vec_weights)

    mem = copy(dict_c_inputs[:mem])

    igraph_leiden!(
        dict_c_inputs[:adj],
        dict_c_inputs[:wgt],
        mem,
        resolution_parameter,
        beta,
        igraph_c_lib;
        kwargs...
    )

    return Int64.(mem)
end

end
