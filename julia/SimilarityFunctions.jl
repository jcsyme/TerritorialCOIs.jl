module SimilarityFunctions

# load required modules
using DataFrames
# local modules
using SimilarityFieldObjects

# export functions and structures
export get_weights
export get_weights_groups
export inner_prod
export similarity_cosine
export similarity_euclidean
export similarity_normalized_angle
export similarity_trivial
export SimilarityFunction
export validate_similarity_components!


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


##  get the normalized angle (divided by pi/2) between population categories with weights vec_sim_weights
function similarity_normalized_angle(matrix_1::Array{Int64, 2}, matrix_2::Array{Int64, 2}, vec_sim_weights::Array{Float64, 1}; replace_nans::Float64 = 0.5)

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

        if !(function_name in valid_similarity_functions)
            error("Invalid function_name '$(function_name)': Valid values are $(print_valid_values(valid_similarity_functions)).")
        end

        """
            func(m_i::Array{Int64, 2}, m_j::Array{Int64, 2}, vec_field_weights::Array{Float64, 2}; kwargs...)
        """
        function func(m_i::Array{Int64, 2}, m_j::Array{Int64, 2}, vec_field_weights::Array{Float64, 1}; kwargs...)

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

##  function to get weights by similarity group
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



##  use get_weights to generate the weights before passing to community detection

"""
    Retrieve weights along edges based on similarity function, input dataset, and weight groups. Returns a vector v of weights; v_i is the weight associated with row i of df_adjmat.

    get_weights(
        df_adjmat::DataFrame,
        df_data_by_vertex::DataFrame,
        similarity_function::SimilarityFunction,
        similarity_fields::SimilarityFields,
        dict_sim_groups_to_weights::Dict{Int64, Float64} = Dict{Int64, Float64}();
        field_edge_key::Symbol = :edge_id,
        field_edge_vi::Symbol = :vertex_i,
        field_edge_vj::Symbol = :vertex_j,
        field_vertex_key::Symbol = :vertex_id,
        kwargs...
    ) -> Vector

    Function Arguments
    ------------------
    df_adjmat: data frame, long by :edge_id, of vertices (:vertex_i and :vertex_j), and a default weight.

    df_data_by_vertex: data used to generate similarity scores. Weights for field groups are specified in dict_sim_groups_to_weights.

    similarity_function: SimilarityFunction struct containing the similarity funciton to use.

    similarity_fields: SimilarityFields struct containing information on fields to use for calculating similarity scores across datasets.

    dict_sim_groups_to_weights: dictionary of weights by similarity group.

    Keyword Arguments
    -----------------
    field_edge_key::Symbol = :edge_id

    field_edge_vi::Symbol = :vertex_i

    field_edge_vj::Symbol = :vertex_j

    field_vertex_key::Symbol = :vertex_id

    kwargs... : passed to similarity_function.func
"""
function get_weights(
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
    kwargs...
)

    # get groups and check that the input weight dictionary is well-defined
    dict_group_to_fields, dict_field_to_group = get_weights_groups(df_data_by_vertex, similarity_fields, fields_key)
    groups = sort(collect(keys(dict_group_to_fields)))
    dict_sim_groups_to_weights = (length(dict_sim_groups_to_weights) == 0) ? Dict(zip(groups, ones(length(groups)))) : dict_sim_groups_to_weights
    check_keys!(dict_sim_groups_to_weights, groups)

    # get similarity fields and weights to be used in function
    fields_similarity = vcat([dict_group_to_fields[x] for x in groups]...)
    vec_similarity_weights = [dict_sim_groups_to_weights[x] for x in groups]
    weight_total = sum(vec_similarity_weights)


    # verify vertex data frame
    fields_by_vertex = [[field_vertex_key]; fields_similarity]
    check_fields!(df_data_by_vertex, fields_by_vertex)
    df_data_by_vertex = select(df_data_by_vertex, fields_by_vertex)
    df_data_by_vertex = filter(x -> (x[field_vertex_key] !== missing), df_data_by_vertex)
    # verify edges data frame
    df_edges = copy(df_adjmat)
    check_fields!(df_edges, [field_edge_key, field_edge_vi, field_edge_vj])

    # split off, then merge in similarity data (will create two arrays)
    df_edges_i = select(df_edges, [field_edge_key, :vertex_i])
    df_edges_i = leftjoin(df_edges_i, select(df_data_by_vertex, fields_by_vertex), on = :vertex_i => :vertex_id)
    sort!(df_edges_i, [:edge_id])
    # split j
    df_edges_j = select(df_edges, [:edge_id, :vertex_j])
    df_edges_j = leftjoin(df_edges_j, select(df_data_by_vertex, fields_by_vertex), on = :vertex_j => :vertex_id)
    sort!(df_edges_j, [:edge_id]);

    # weight similarity between groups, not within them (e.g., weight language, ethnicity, etc.)
    vec_w = zeros(nrow(df_edges))

    # parallelize this
    for group in groups

        fields_ext = dict_group_to_fields[group]
        weight = dict_sim_groups_to_weights[group]
        vec_field_weights = ones(length(fields_ext))

        # create the matrices
        m_i = coalesce.(Matrix(df_edges_i[:, fields_ext]), 0)
        m_j = coalesce.(Matrix(df_edges_j[:, fields_ext]), 0);

        vec_w_cur = similarity_function.func(m_i, m_j, vec_field_weights; kwargs...)
        vec_w += (weight/weight_total)*vec_w_cur
    end

    return vec_w

end

end
