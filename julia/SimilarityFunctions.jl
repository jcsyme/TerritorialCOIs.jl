#=
module SimilarityFunctions

# load required modules
using DataFrames
using LinearAlgebra
# local modules
using SimilarityFieldObjects
using SupportFunctions

# export functions and structures
export get_weight_coefficients
export get_weights
export get_weights_groups
export inner_prod
export similarity_cosine
export similarity_euclidean
export similarity_normalized_angle
export similarity_trivial
export SimilarityFunction
export validate_similarity_components!
=#

##########################
###                    ###
###    BUILD MODULE    ###
###                    ###
##########################

##  function for getting the dot product of rows across mat_1 and mat_2
function inner_prod(mat_1::Array{Int64, 2}, mat_2::Array{Int64, 2})
    return sum.(eachrow(mat_1.*mat_2))
end

function inner_prod(mat_1::Array{Float64, 2}, mat_2::Array{Float64, 2})
    return sum.(eachrow(mat_1.*mat_2))
end

##  validate shape of matrices
function validate_similarity_components!(matrix_1::Array{Int64, 2}, matrix_2::Array{Int64, 2}, vec_sim_weights::Array{Float64, 1})
    # validate number of similarity parameters
    if length(Set([length(vec_sim_weights), size(matrix_1)[2], size(matrix_2)[2]])) != 1
        error("Invalid column dimensions: the number of columns in matrix_1 and matrix_2 should be equal to the length of vector of weights.")
    end
    # validate matrices
    if size(matrix_1) != size(matrix_2)
        error("Invalid matrix dimensions: matrix_1 and matrix_2 should have the same dimension.")
    end
    # check weights
    if (maximum(vec_sim_weights) <= 0) | (minimum(vec_sim_weights) < 0)
        error("Invalid weights: weights should be non-negative with at least one value > 0.")
    end
end

##  get the cosine of the angle between population categories with weights vec_sim_weights
function similarity_cosine(matrix_1::Array{Int64, 2}, matrix_2::Array{Int64, 2}, vec_sim_weights::Array{Float64, 1}; replace_nans::Float64 = cos(pi/4))

    # validate similarity components
    validate_similarity_components!(matrix_1, matrix_2, vec_sim_weights)

    # build weighted matrices (no need to normalize, this is done in v_norm_i and v_norm_j)
    d_w = diagm(vec_sim_weights)
    mw_1 = matrix_1 * d_w
    mw_2 = matrix_2 * d_w

    v_norm_i = inner_prod(mw_1, mw_1).^(1/2)
    v_norm_j = inner_prod(mw_2, mw_2).^(1/2)
    v_dot_ij = inner_prod(mw_1, mw_2);

    wt = (v_dot_ij)./(v_norm_i .* v_norm_j)
    wt = replace(wt, NaN => replace_nans)

    return wt
end


##  get the euclidean distance between categorical proportions
function similarity_euclidean(matrix_1::Array{Int64, 2}, matrix_2::Array{Int64, 2}, vec_sim_weights::Array{Float64, 1})

    # validate similarity components
    validate_similarity_components!(matrix_1, matrix_2, vec_sim_weights)

    # build weighted matrices
    d_w = diagm(vec_sim_weights)
    v_ones = ones(length(vec_sim_weights))
    w_norm = sum(d_w)^(1/2)

    m_1_props = replace(matrix_1 ./ (matrix_1 * v_ones), NaN => 1/length(vec_sim_weights))
    m_2_props = replace(matrix_2 ./ (matrix_2 * v_ones), NaN => 1/length(vec_sim_weights))

    wt = 1 .- ((((m_1_props .- m_2_props).^2) * v_ones).^(1/2))./w_norm

    return wt
end


"""
## Information

Get the normalized angle (divided by pi/2) between population categories with 
    weights vec_sim_weights


## Constructs

```
function similarity_normalized_angle(
    matrix_1::Array{Int64, 2}, 
    matrix_2::Array{Int64, 2}, 
    vec_sim_weights::Array{Float64, 1}; 
    replace_nans::Float64 = 0.5
)
```

"""
function similarity_normalized_angle(
    matrix_1::Array{Int64, 2}, 
    matrix_2::Array{Int64, 2}, 
    vec_sim_weights::Array{Float64, 1}; 
    replace_nans::Float64 = 0.5
)

    # validate similarity components
    validate_similarity_components!(matrix_1, matrix_2, vec_sim_weights)

    # build weighted matrices (no need to normalize, this is done in v_norm_i and v_norm_j)
    d_w = diagm(vec_sim_weights)
    mw_1 = matrix_1 * d_w
    mw_2 = matrix_2 * d_w

    v_norm_i = inner_prod(mw_1, mw_1).^(1/2)#norm.(eachrow(mw_1))
    v_norm_j = inner_prod(mw_2, mw_2).^(1/2)#norm.(eachrow(mw_2))
    v_dot_ij = inner_prod(mw_1, mw_2)

    wt = (v_dot_ij)./(v_norm_i .* v_norm_j)
    wt = bound_value(wt, (0.0, 1.0))
    wt = 1 .- acos.(wt).*(2/pi)
    wt = replace(wt, NaN => replace_nans)

    return wt
end


##  get the cosine of the angle between population categories with weights vec_sim_weights
function similarity_trivial(matrix_1::Array{Int64, 2}, matrix_2::Array{Int64, 2}, vec_sim_weights::Array{Float64, 1}; replace_nans::Float64 = cos(pi/4))

    # validate similarity components
    validate_similarity_components!(matrix_1, matrix_2, vec_sim_weights)

    # return the trivil weighting (unweighted adjacency matrix)
    wt = ones(size(matrix_1)[1])

    return wt
end


####################
#    STRUCTURES    #
####################

## check validity of similarity function
struct SimilarityFunction
    function_name::String
    func::Function
    valid_similarity_functions::Array{String, 1}

    function SimilarityFunction(function_name)

        valid_similarity_functions = ["cosine", "euclidean", "normalized_angle", "trivial"]

        # default?
        function_name_default = "normalized_angle"
        if !(function_name in valid_similarity_functions)
            @error("Invalid function_name '$(function_name)': Valid values are $(print_valid_values(valid_similarity_functions)). Setting to default of '$(function_name_default)'.")
            function_name = function_name_default
        end

        """
        func(m_i::Array{Int64, 2}, m_j::Array{Int64, 2}, vec_field_weights::Array{Float64, 2}; kwargs...)
        """
        function func(
            m_i::Array{Int64, 2}, 
            m_j::Array{Int64, 2}, 
            vec_field_weights::Array{Float64, 1}; 
            kwargs...
        )

            if function_name == "cosine"
                dict_kwargs = check_kwargs(similarity_cosine; kwargs...)
                vec_w = similarity_cosine(m_i, m_j, vec_field_weights; dict_kwargs...)
            elseif function_name == "normalized_angle"
                dict_kwargs = check_kwargs(similarity_normalized_angle; kwargs...)
                vec_w = similarity_normalized_angle(m_i, m_j, vec_field_weights; dict_kwargs...)
            elseif function_name == "euclidean"
                dict_kwargs = check_kwargs(similarity_euclidean; kwargs...)
                vec_w = similarity_euclidean(m_i, m_j, vec_field_weights; dict_kwargs...)
            elseif similarity_function.function_name == "trivial"
                dict_kwargs = check_kwargs(similarity_trivial; kwargs...)
                vec_w = similarity_trivial(m_i, m_j, vec_field_weights; dict_kwargs...)
            end

            return vec_w
        end


        return new(
            function_name,
            func,
            valid_similarity_functions
        )
    end
end


###################
#    FUNCTIONS    #
###################

"""
Get coefficients to use in weighted sums (normalized)

```
get_weight_coefficients(
    vec_weights::Vector{Float64};
    log_bounds::Tuple{Float64, Float64},
    log_norm::Bool = true,
)
```

##  Function Arguments

- `vec_weights`: vector of weights to renormalize


##  Keyword Arguments

- `log_bounds`: bounds to specify on vector if applying log transformation (
    should be tuple of form (a, b) where a close to 0.0 and b close to 1.0)
- `log_norm`: if True, will transform vec_weights before renormalization as 
    f(x) = -log(x) (use if x ~ U(0, 1))
- `preserve_zeros`: if true, will not apply log to zeros in vectors with at 
    least one non-zero entry
- `return_vector_only`: set to tru to return the vector only (no tuple)
"""
function get_weight_coefficients(
    vec_weights::Vector{Float64};
    log_bounds::Union{Tuple{Float64, Float64}, Nothing} = nothing,#(0.00001, 0.99999),
    log_norm::Bool = true,
    preserve_zeros::Bool = true,
    return_vector_only::Bool = false,
)::Union{Tuple{Vector{Float64}, Float64}, Vector{Float64}}

    vec_out = Float64.(vec_weights)

    # apply the log transformation? if all values are 0/1, then ignore
    if log_norm & !(issubset(Set(vec_out), Set([0.0, 1.0])))

        vec_out = !isa(log_bounds, Nothing) ? bound_value(vec_out, log_bounds) : vec_out
        inds = findall(x -> (x != 0.0), vec_out)

        for i in inds
            vec_out[i] = -1 * log(vec_out[i])
        end
    
    end

    weight_total = sum(vec_out)

    out = return_vector_only ? vec_out : (vec_out, weight_total)

    return out
end



"""
Get weights by similarity group. 

```
get_weights_groups(
    df_sim::DataFrame,
    similarity_fields::SimilarityFields,
    fields_key::Array{Symbol, 1}
)
```

Returns 
"""
function get_weights_groups(
    df_sim::DataFrame,
    similarity_fields::SimilarityFields,
    fields_key::Array{Symbol, 1}
)
    # map code prefixs to group
    dict_code_prefix_to_group = get(similarity_fields.attribute_similarity_fields_group_id.field_maps, "field_code_prefix_to_similarity_fields_group_id", nothing)
    all_code_prefixes = sort(collect(keys(dict_code_prefix_to_group)))

    #inds_data = findall(x -> (!(x in fields_key)), Symbol.(names(df_sim)))
    fields_data = [x for x in Symbol.(names(df_sim)) if !(x in fields_key)]
    mask_groups = zeros(length(fields_data))
    inds_field_data = collect(1:length(fields_data))

    i = 1
    fields_drop = Array{Symbol, 1}()
    dict_group_to_fields = Dict{Int64, Array{Symbol, 1}}()
    dict_field_to_group = Dict{Symbol, Int64}()

    while (length(inds_field_data) > 0)

        if i <= length(all_code_prefixes)
            code_prefix = all_code_prefixes[i]
            # get the group, regular expression, and initialize the index mask
            group = dict_code_prefix_to_group[code_prefix]
            regex_match = Regex("$(code_prefix)(.+)")
            mask_group_cur = zeros(length(fields_data))

            # get indices
            inds_group_cur = [((match(regex_match, String(fields_data[x])) != nothing) ? x : 0) for x in inds_field_data]
            inds_group_cur = filter(x -> (x > 0), inds_group_cur)

            # build dictionaries
            dict_group_to_fields[Int64(group)] = fields_data[inds_group_cur]
            dict_field_to_group = merge(dict_field_to_group, Dict(zip(fields_data[inds_group_cur], [Int64(group) for x in inds_group_cur])))

            # build mask
            mask_group_cur[inds_group_cur] .= group
            mask_groups += mask_group_cur

        else
            fields_drop = fields_data[inds_field_data]
            inds_group_cur = inds_field_data
            break
        end

        inds_field_data = setdiff(inds_field_data, inds_group_cur)
        i += 1
    end

    # get mask groups, then put together an indexing dictionary
    mask_groups = Int64.(mask_groups)

    return dict_group_to_fields, dict_field_to_group
end



"""
Retrieve weights along edges based on similarity function, input dataset, and weight groups. Returns a vector v of weights; v_i is the weight associated with row i of df_adjmat.

# Constructs

```
get_weights(
    df_adjmat::DataFrame,
    df_data_by_vertex::DataFrame,
    similarity_function::SimilarityFunction,
    similarity_fields::SimilarityFields,
    fields_key::Array{Symbol, 1},
    dict_sim_groups_to_weights::Dict{Int64, Float64} = Dict{Int64, Float64}();
    field_edge_key::Symbol = :edge_id,
    field_edge_vi::Symbol = :vertex_i,
    field_edge_vj::Symbol = :vertex_j,
    field_vertex_key::Symbol = :vertex_id,
    log_norm::Bool = true,
    return_weight_matrix::Bool = false,
    kwargs...
)
```


```
get_weights(
    graph::SFGraph,
    df_data_by_vertex::DataFrame,
    similarity_function::SimilarityFunction,
    similarity_fields::SimilarityFields,
    fields_key::Array{Symbol, 1},
    dict_sim_groups_to_weights::Dict{Int64, Float64} = Dict{Int64, Float64}();
    kwargs...
)
```


# Function Arguments

- `df_adjmat`: `DataFrame` giving the adjacency matrix to use to calculate weights
- `graph`: `Graph` object (see `SupportFunctions`) containing vertices and edges
- `df_data_by_vertex`: data used to generate similarity scores. Weights for field groups are specified in `dict_sim_groups_to_weights`.
- `similarity_function`: `SimilarityFunction` struct containing the similarity funciton to use.
- `similarity_fields`: `SimilarityFields` struct containing information on fields to use for calculating similarity scores across datasets.
- `fields_key`: key fields in `df_data_by_vertex` database
- `dict_sim_groups_to_weights`: dictionary of weights by similarity group.


# Keyword Arguments

- `field_edge_key`: key to use to idenfity edges
- `field_edge_vi`: field identifiying vertex i in each edge
- `field_edge_vj`: field identifiying vertex j in each edge
- `field_vertex_key`: key to use to idenfity vertices
- `log_norm`: apply negative log transformation before normalization? 
    * If `true`, vectors follow a dirichlet distribution and individual 
        fractions tend to be right-skewed, bunching near 0. However, testing 
        shows this approach shows a higher frequency of high-valued fractions in 
        addition to higher variance, both of which better support factor 
        analysis and bootstrap calibration.
        See `https://stats.stackexchange.com/questions/14059/generate-uniformly-distributed-weights-that-sum-to-unity` for more.
    * If `false`, individual factor distributions have a higher density near 0.5
        and high values of fractions are generally absent with higher numbers of
        dimensions.
- `return_weight_matrix`: return the matrix of weights (ordered by similarity
    group) instead of a vector of weights?
- `kwargs`: passed to `similarity_function.func`
"""
function get_weights(
    df_adjmat::DataFrame,
    df_data_by_vertex::DataFrame,
    similarity_function::SimilarityFunction,
    similarity_fields::SimilarityFields,
    fields_key::Array{Symbol, 1};
    dict_sim_groups_to_weights::Dict{Int64, Float64} = Dict{Int64, Float64}(),
    field_edge_key::Symbol = :edge_id,
    field_edge_vi::Symbol = :vertex_i,
    field_edge_vj::Symbol = :vertex_j,
    field_vertex_key::Symbol = :vertex_id,
    log_norm::Bool = true,
    return_weight_matrix::Bool = false,
    kwargs...
)
    # operate on a copy to improve speed in selection and filtering
    df_cp_data_by_vertex = copy(df_data_by_vertex)

    # get groups and check that the input weight dictionary is well-defined
    dict_group_to_fields, dict_field_to_group = get_weights_groups(
        df_cp_data_by_vertex, 
        similarity_fields, 
        fields_key
    )
    groups = sort(collect(keys(dict_group_to_fields)))

    # vertify the dictionary
    dict_sim_groups_to_weights = (
        (length(dict_sim_groups_to_weights) == 0) 
        ? Dict(zip(groups, ones(length(groups)))) 
        : dict_sim_groups_to_weights
    )
    check_keys!(dict_sim_groups_to_weights, groups)
    
    # get similarity fields and weights to be used in function
    fields_similarity = vcat([dict_group_to_fields[x] for x in groups]...)
    vec_similarity_weights = Vector{Float64}([dict_sim_groups_to_weights[x] for x in groups])

    # apply weight transformation and retrieve denominator (weight_total)
    vec_similarity_weights, weight_total = get_weight_coefficients(
        vec_similarity_weights;
        log_norm = log_norm,
    )
    dict_weights = Dict(
        (i[2], vec_similarity_weights[i[1]]/weight_total) 
        for i in enumerate(groups)
    )
    
    # verify vertex data frame
    fields_by_vertex = [[field_vertex_key]; fields_similarity]
    check_fields!(df_cp_data_by_vertex, fields_by_vertex)
    select!(df_cp_data_by_vertex, fields_by_vertex)
    filter!(x -> (x[field_vertex_key] !== missing), df_cp_data_by_vertex)

    # verify edges data frame
    df_edges = copy(df_adjmat)
    check_fields!(df_edges, [field_edge_key, field_edge_vi, field_edge_vj])

    # get matrices of vertex attributes ordered by edges (for i and j) using get_leftjoin_ordered_right_matrix (see SupportFunctions)
    mat_i, dict_field_inds_i = get_leftjoin_ordered_right_matrix(
        df_edges,
        rename(df_cp_data_by_vertex, field_vertex_key => field_edge_vi)
    )
    mat_j, dict_field_inds_j = get_leftjoin_ordered_right_matrix(
        df_edges,
        rename(df_cp_data_by_vertex, field_vertex_key => field_edge_vj)
    )

    # weight similarity between groups, not within them (e.g., weight language, ethnicity, etc.)
    vec_w = zeros(nrow(df_edges))
    arr_weights_out = return_weight_matrix ? Float64.(zeros(nrow(df_edges), length(groups))) : nothing

    # parallelize this?
    for group in enumerate(groups)
        
        group_ind, group = group

        # get field indices
        fields_ext = get(dict_group_to_fields, group, nothing)
        weight_group = get(dict_weights, group, nothing)        
        (isa(fields_ext, Nothing) | isa(weight_group, Nothing)) && continue

        field_inds_i = get.((dict_field_inds_i, ), fields_ext, -1)
        field_inds_j = get.((dict_field_inds_j, ), fields_ext, -1)

        # get similarity function value
        vec_w_cur = similarity_function.func(
            mat_i[:, field_inds_i],
            mat_j[:, field_inds_j],
            ones(length(fields_ext));
            kwargs...
        )
        vec_w += vec_w_cur*weight_group

        if return_weight_matrix
            arr_weights_out[:, group_ind] = vec_w_cur
        end
    end

    df_cp_data_by_vertex = nothing
    df_edges = nothing
    mat_i = nothing
    mat_j = nothing

    out = return_weight_matrix ? (vec_w, arr_weights_out) : vec_w

    return out
end

# dispatch using a graph object
function get_weights(
    graph::SFGraph,
    df_data_by_vertex::DataFrame,
    similarity_function::SimilarityFunction,
    similarity_fields::SimilarityFields,
    fields_key::Array{Symbol, 1},
    dict_sim_groups_to_weights::Dict{Int64, Float64} = Dict{Int64, Float64}();
    kwargs...
)

    check_fields!(df_data_by_vertex, [graph.field_vertex_id])

    return get_weights(
        graph.edges,
        df_data_by_vertex,
        similarity_function,
        similarity_fields,
        fields_key;
        dict_sim_groups_to_weights,
        field_edge_key = graph.field_edge_id,
        field_edge_vi = graph.field_vertex_i,
        field_edge_vj = graph.field_vertex_j,
        field_vertex_key = graph.field_vertex_id,
        kwargs...
    )

end

# end
