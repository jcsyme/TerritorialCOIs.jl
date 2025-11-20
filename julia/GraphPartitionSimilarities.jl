"""See Poulin and Theberge, 2021
Comparing Graph Clusterings:
Set partition measures vs. Graph-aware measures
"""


"""Calculate the Adjusted Rand Index (see Poulin and Theberge, 2021) for two
    community partitions.

# Constructs

```
calculate_adjusted_rand_index(
    graph::SFGraph,
    vec_mem_x::Vector,
    vec_mem_y::Vector,
)
```

## Function Arguments

graph : SFGraph
    SFGraph, which contains sparse edges DataFrame and vertex attribute 
    DataFrame, used to calculate metric
vec_mem_x : Vector
    Membership vector x representing a Partition. ``x_i`` gives the
    index of the element in partition ``X`` to which ``v_i`` belongs
vec_mem_y : Vector
    Membership vector y representing a Partition. ``y_i`` gives the
    index of the element in partition ``Y`` to which ``v_i`` belongs 
"""
function calculate_adjusted_rand_index(
    graph::SFGraph,
    vec_mem_x::Vector,
    vec_mem_y::Vector,
)
    ##  INITIALIZATION

    #get_adjusted_rand_index
    df_edges, dict_fields = get_graph_partition_similarity_components(
        graph,
        vec_mem_x,
        vec_mem_y,
    );
    
    # setup dictionary of fields
    field_b_x = dict_fields[:field_b_x]
    field_b_y = dict_fields[:field_b_y]


    ##  START THE CALCULATION
    
    vec_b_x = df_edges[:, field_b_x]
    vec_b_y = df_edges[:, field_b_y]
    b_x = sum(vec_b_x)
    b_y = sum(vec_b_y)
    n_e = graph.dims[2]

    # divide into comopnents for clarify
    comp_b_abe = b_x*b_y/n_e
    num = vec_b_x'*vec_b_y - comp_b_abe
    denom = (b_x + b_y)/2 - comp_b_abe

    out = num/denom

    return out
end



"""Get the distribution of ARI for all pairs of communities between different 
    parameterizations. Will produce ARI for all n_a*n_b 

# Constructs

```
get_ari_within_parameterization(
    matrix_comms::Matrix{Int64}
)
```

##  Function Arguments

matrix_comms_a : Matrix{Int64}
    Community membership matrix for parameterization a, long by number of 
    vertices and wide by number of runs.

matrix_comms_b : Matrix{Int64}
    Community membership matrix for parameterization b, long by number of 
    vertices and wide by number of runs.
"""
function get_ari_between_parameterization(
    matrix_comms_a::Matrix{Int64},
    matrix_comms_b::Matrix{Int64},
)

    n_a = size(matrix_comms_a)[2]
    n_b = size(matrix_comms_b)[2]
    
    # initialize output
    ari_between_inds = zeros(Float64, n_a*n_b, )
    k = 1
    
    # calculate adjusted rand index _within_ parameterization
    for i in 1:size(matrix_comms_a)[2], j in 1:size(matrix_comms_b)[2]
        ari = calculate_adjusted_rand_index(
            graph,
            matrix_comms_a[:, i],
            matrix_comms_b[:, j]
        )
    
        ari_between_inds[k] = ari
        k += 1
    end

    return ari_between_inds
end



"""Get the distribution of ARI for all pairs of runs. Used to estimate stability 
    of partition estimation. Will have ``binom(n, 2)`` elements 
    (i.e., ``n*(n - 1)/2``)

# Constructs

```
get_ari_within_parameterization(
    matrix_comms::Matrix{Int64}
)
```

##  Function Arguments

matrix_comms : Matrix{Int64}
    Community membership matrix, long by number of vertices and wide by number
    of runs.
"""
function get_ari_within_parameterization(
    matrix_comms::Matrix{Int64}
)
    # initialize
    n = size(matrix_comms)[2]
    ari_within_inds = zeros(Float64, Int64(n*(n - 1)/2), )
    k = 1
    
    # calculate adjusted rand index _within_ parameterization
    for i in 2:size(matrix_comms)[2], j in 1:(i - 1)
        ari = calculate_adjusted_rand_index(
            graph,
            matrix_comms[:, i],
            matrix_comms[:, j]
        )
    
        ari_within_inds[k] = ari
        k += 1
    end

    return ari_within_inds
end



"""Field representing ``b_{\textbf{A}}``
"""
function get_bpartition_field(
    partition::Symbol,
)
    field_out = Symbol("b_$(partition)")
    return field_out
end



"""Get the community membership field for partition a in df_edges. Option to
    specify kind if adding for :i and :j
"""
function get_cm_field(
    partition::Symbol,
    kind::Union{Symbol, Nothing} = nothing,
)
    field_out = "community_membership_$(partition)"
    !isa(kind, Nothing) && (field_out = "$(field_out)_$(kind)")

    field_out = Symbol(field_out)
    
    return field_out
end



"""Calculate the Adjusted Rand Index (see Poulin and Theberge, 2021) for two
    community partitions.


"""
function get_edge_membership_dataframe_for_partitions(
    graph::SFGraph,
    vec_mem_x::Vector,
    vec_mem_y::Vector,
)
    ##  INITIALIZATION
    
    # add in fields to edges
    fields_ext = [
        graph.field_vertex_i,
        graph.field_vertex_j
    ]
    df_edge = copy(graph.edges[:, fields_ext])
    
    for partition in [:x, :y], kind in [:i, :j]
        vec = (partition == :x) ? vec_mem_x : vec_mem_y
        
        merge_vertex_attribute_to_edge!(
            graph,
            df_edge,
            vec,
            get_cm_field(partition),
            kind,
        )
    end
    
    return df_edge
end



"""Calculate components for various graph partition similarity
    measures, including b_A and b_B


"""
function get_graph_partition_similarity_components(
    graph::SFGraph,
    vec_mem_x::Vector,
    vec_mem_y::Vector,
)
    ##  INITIALIZATION

    # get fields 
    partition_name_x = :x
    partition_name_y = :y
    
    # add in fields to edges
    df_edges = get_edge_membership_dataframe_for_partitions(
        graph,
        vec_mem_x,
        vec_mem_y,
    )

    # fields to combine
    field_x_i = get_cm_field(partition_name_x, :i)
    field_x_j = get_cm_field(partition_name_x, :j)
    field_y_i = get_cm_field(partition_name_y, :i)
    field_y_j = get_cm_field(partition_name_y, :j)

    # get the binary membership specification for each edge
    field_b_x = get_bpartition_field(partition_name_x)
    field_b_y = get_bpartition_field(partition_name_y)
    vec_b_x = (df_edges[:, field_x_i] .== df_edges[:, field_x_j])
    vec_b_y = (df_edges[:, field_y_i] .== df_edges[:, field_y_j])

    # add to the dataframe
    df_edges[:, field_b_x] = vec_b_x
    df_edges[:, field_b_y] = vec_b_y
    
    # setup dictionary of fields
    dict_fields = Dict(
        :field_x_i => field_x_i,
        :field_x_j => field_x_j,
        :field_y_i => field_y_i,
        :field_y_j => field_y_j,
        :field_b_x => field_b_x,
        :field_b_y => field_b_y,
    )

    
    out = (df_edges, dict_fields, )
    
    return out
end



function merge_vertex_attribute_to_edge!(
    graph::SFGraph,
    df_edge::DataFrame,
    vec_vertex_attribute::Vector,
    field_attribute::Symbol,
    kind::Symbol,
)
    # some checks
    if size(vec_vertex_attribute)[1] != graph.dims[1]
        error("Invalid length $(size(vec_vertex_attribute)[1]) of vertex attribute vector. Must have length $(graph.dims[1])")
    end

    if !(kind in [:i, :j])
        error("Invalid $(kind) specified; must be :i or :j")
    end

    
    # build the vertex component
    field_new = Symbol("$(field_attribute)_$(kind)")
    field_vertex = (kind == :i) ? graph.field_vertex_i : graph.field_vertex_j
    df_vert = DataFrame(
        Dict(
            field_vertex => 0:(graph.dims[1] - 1),
            field_new => vec_vertex_attribute
        )
    )

    # merge into df edge
    leftjoin!(
        df_edge,
        df_vert,
        on = [field_vertex],
    )

    return nothing
end



