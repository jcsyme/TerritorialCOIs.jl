####################
#    STRUCTURES    #
####################

## check validity of similarity function
struct SimilarityFunction
    function_name::String
    valid_similarity_functions

    function SimilarityFunction(function_name)

        valid_similarity_functions = ["cosine", "euclidean", "normalized_angle", "trivial"]

        if !(function_name in valid_similarity_functions)
            error("Invalid function_name '$(function_name)': Valid values are $(print_valid_values(valid_similarity_functions)).")
        end

        return new(function_name, valid_similarity_functions)
    end
end


###################
#    FUNCTIONS    #
###################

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
function similarity_cosine(matrix_1::Array{Int64, 2}, matrix_2::Array{Int64, 2}, vec_sim_weights::Array{Float64, 1}, replace_nans::Float64 = cos(pi/4))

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

##  get the normalized angle (divided by pi/2) between population categories with weights vec_sim_weights
function similarity_normalized_angle(matrix_1::Array{Int64, 2}, matrix_2::Array{Int64, 2}, vec_sim_weights::Array{Float64, 1}, replace_nans::Float64 = cos(pi/4))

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
    wt = 1 .- acos.(wt).*(2/pi)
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

##  get the cosine of the angle between population categories with weights vec_sim_weights
function similarity_trivial(matrix_1::Array{Int64, 2}, matrix_2::Array{Int64, 2}, vec_sim_weights::Array{Float64, 1}, replace_nans::Float64 = cos(pi/4))

    # validate similarity components
    validate_similarity_components!(matrix_1, matrix_2, vec_sim_weights)

    # return the trivil weighting (unweighted adjacency matrix)
    wt = ones(size(matrix_1)[1])

    return wt
end

##  use get_weights to generate the weights before passing to community detection
function get_weights(
    df_adjmat::DataFrame,
    df_data_by_vertex::DataFrame,
    dict_sim_fields_to_field_weights::Dict{Symbol, Float64},
    similarity_function::SimilarityFunction,
    field_edge_key::Symbol = :edge_id,
    field_edge_vi::Symbol = :vertex_i,
    field_edge_vj::Symbol = :vertex_j,
    field_vertex_key::Symbol = :vertex_id
)

    # get similarity fields and weights to be used in function
    fields_similarity = collect(keys(dict_sim_fields_to_field_weights))
    vec_field_weights = [dict_sim_fields_to_field_weights[x] for x in fields_similarity]

    # verity vertex data frame
    fields_by_vertex = [[field_vertex_key]; fields_similarity]
    check_fields!(df_data_by_vertex, fields_by_vertex)
    df_data_by_vertex = select(df_data_by_vertex, fields_by_vertex)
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

    # create the matrices
    m_i = coalesce.(Matrix(df_edges_i[:, fields_similarity]), 0)
    m_j = coalesce.(Matrix(df_edges_j[:, fields_similarity]), 0);


    if similarity_function.function_name == "cosine"
        vec_w = similarity_cosine(m_i, m_j, vec_field_weights)
    elseif similarity_function.function_name == "normalized_angle"
        vec_w = similarity_normalized_angle(m_i, m_j, vec_field_weights)
    elseif similarity_function.function_name == "euclidean"
        vec_w = similarity_euclidean(m_i, m_j, vec_field_weights)
    elseif similarity_function.function_name == "trivial"
        vec_w = similarity_trivial(m_i, m_j, vec_field_weights)
    end

    return vec_w

end
