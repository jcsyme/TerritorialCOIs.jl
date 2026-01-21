"""See Abrishami et al. 2019 for distances


GEOMETRY OF GRAPH PARTITIONS VIA OPTIMAL TRANSPORT
"""


@everywhere begin
    """
    
    ##  Function Arguments
    
    L : SharedArray
        Array of total variation indices
    Z : SharedArray
        Array of zeros, used for calculation
    vec_weights_a : Vector
        Vector of weighted partition elements (partition A)
    vec_weights_b : Vector
        Vector of weighted partition elements (partition B)
    m_l : Int64
        Number of rows of L to access. 
    n_l : Int64
        Number of columns of L to access
    w : Int64
        Worker index
    
    ##  Keyword Arguments
    
    use_ij_union : Bool
        Instead of R0 and R1 index matrices for summation, use the
        union? This is faster on small partitions, but could be slower
        with larger partitions. 
    """
    @inline function calculate_variation_component!(
        L::SharedArray,
        m_l::Int64,
        n_l::Int64,
        Z::SharedArray,
        dict_ind_map_a::Dict,
        dict_ind_map_b::Dict,
        R0::Matrix,
        R1::Matrix,
        vec_weights_a::Vector,
        vec_weights_b::Vector,
        w::Int64;
        use_ij_union::Bool = true,
    )
        # initialiize some indices and trackers
        j_prev = -1
        n_z = size(Z)[1]
        nrow_l = size(L)[1]
        inds_i = 1:n_z
        inds_j = 1:n_z
        
        jz_1 = 2*w - 3
        jz_2 = 2*w - 2
        
        @inbounds for ind in localindices(L)
            
            # get partition indices i and j--since L can house more than the submatrix, skip rows/cols outside of current mat
            i = Int64((ind - 1)%nrow_l + 1)
            j = Int64((ind - i)/nrow_l + 1)
    
    
            ##  SKIP CONDITIONS
            #   1. if outside bounds of current subindices
            ((i > m_l) || (j > n_l)) && continue
    
            #   2. If they can't overlap
            if !check_overlap_possible_unsafe(
                dict_ind_map_a[i - 1], 
                dict_ind_map_b[j - 1]
            )
                #@inbounds L[ind] = 1
                continue
            end
    
            
            # update column index?
            if j != j_prev
                
                # clear column
                Z[inds_j, jz_2] .= 0
    
                # retrieve new column indices and set weights appropriately
                inds_j = dict_ind_map_b[j - 1]
                Z[inds_j, jz_2] .= vec_weights_b[inds_j]
                j_prev = j
            end
    
            
            # update row values and grab current iteration
            Z[inds_i, jz_1] .= 0
            inds_i = dict_ind_map_a[i - 1]        
            Z[inds_i, jz_1] .= vec_weights_a[inds_i]
    
            rngs = use_ij_union ? Base.union(inds_i, inds_j) : R0[i, j]:R1[i, j]
            # get ranges to sum
            #r0 = R0[i, j]
            #r1 = R1[i, j] # r0:r1,
            L[ind] = sum(abs.(Z[rngs, jz_1] - Z[rngs, jz_2]))/2
        end
    end
end



"""See Total Variation distance, as described 

First in: 
     G. Herschlag, H. S. Kang, J. Luo, C. V. Graves, S. Bangia, R. Ravier, and J. C.
Mattingly, Quantifying gerrymandering in North Carolina, arXiv:1801.03783, (2018).

Implementation from:
    ARA ABRISHAMI†, NESTOR GUILLEN‡, PARKER RULE§, ZACHARY SCHUTZMAN, 
JUSTIN SOLOMON, THOMAS WEIGHILL AND SI WU. 2019. GEOMETRY OF GRAPH PARTITIONS VIA 
OPTIMAL TRANSPORT.

See Equation 7.2

Partitions can be unbalanced


normalize_weights : Bool
    Set to false to not-normalize the partition membership vectors (i.e., use ``\varomega(v)``)
"""
@inline function construct_total_variation_matrix(
    vec_mem_a::Vector,
    vec_mem_b::Vector;
    L::Union{SharedArray, Nothing} = nothing,
    arr_zeros::Union{SharedArray, Nothing} = nothing,   # n x 2 matrix
    normalize_weights::Bool = true,
    use_ij_union::Bool = true,
    vec_weights::Union{Vector{Float64}, Nothing} = nothing,
)

    # get the number of unique elements in each partition
    n = length(vec_mem_a)
    n_el_a = length(unique(vec_mem_a))
    n_el_b = length(unique(vec_mem_b))
    R0 = zeros(Int64, n_el_a, n_el_b)
    R1 = zeros(Int64, n_el_a, n_el_b)
    
    # initialize shared arrays
    isa(arr_zeros, Nothing) && (arr_zeros = get_shared_zeros(n, ))
    isa(L, Nothing) && (L = get_shared_L(vec_mem_a, vec_mem_b, ))
    arr_zeros .= 0
    L .= 1
    
    # get weights in the same order
    vec_weights_a, dict_ind_map_a = get_partition_mass_vector_by_community(
        vec_mem_a,
        normalize_weights = normalize_weights,
        vec_weights = vec_weights,
    )

    vec_weights_b, dict_ind_map_b = get_partition_mass_vector_by_community(
        vec_mem_b,
        normalize_weights = normalize_weights,
        vec_weights = vec_weights,
    )

    #@everywhere vec_weights_a = $vec_weights_a

    ##  GET RANGE MATRIX--sets index ranges for i, j

    for i in 1:n_el_a
        
        inds_i = dict_ind_map_a[i - 1]
        mi_0, mi_1 = minimum(inds_i), maximum(inds_i)
        
        for j in 1:n_el_b
            
            inds_j = dict_ind_map_b[j - 1]
            mj_0, mj_1 = minimum(inds_j), maximum(inds_j)
            
            R0[i, j] = min(mi_0, mj_0)
            R1[i, j] = max(mi_1, mj_1)
        end
    end

    

    ##  ITERATE OVER EACH COMMUNITY PAIR TO  

    @sync @distributed for w in workers()

        worker_id = myid()
        
        calculate_variation_component!(
            L,
            n_el_a,          # num of submatrix rows
            n_el_b,          # num of submatrix cols
            arr_zeros,
            dict_ind_map_a,
            dict_ind_map_b,
            R0,
            R1,
            vec_weights_a,
            vec_weights_b,
            worker_id;
            use_ij_union = use_ij_union,
        )

        """
        for i in 1:100#n_el_a
            inds_i = dict_ind_map_a[i - 1]
            arr_zeros[inds_i, 1] .= vec_weights_a[inds_i]
    
            #println(i)
            for j in 1:100#n_el_b
                inds_j = dict_ind_map_b[j - 1]
                r0 = R0[i, j]
                r1 = R1[i, j]
                        
                # prepare the array and add weights in
                arr_zeros[inds_j, 2] .= vec_weights_b[inds_j]
    
                # update matrix entry
                L[i, j] = sum(abs.(arr_zeros[r0:r1, 1] - arr_zeros[r0:r1, 2]))/2
                arr_zeros[inds_j, 2] .= 0.0
            end
    
            arr_zeros[inds_i, 1] .= 0.0
        end
        """
    end
    
    return L
end



@everywhere begin
    """Quickly eliminate vectors where the probability of overlapping
        is 0. Returns true if vectors could overlap, false otherwise.
    
    NOTE: assumes indices are sorted.
    """
    @inline function check_overlap_possible(
        inds_i::Vector{Int64},
        inds_j::Vector{Int64},
    )
        # case where either is 0
        if (length(inds_i) == 0) | (length(inds_j) == 0)
            return false
        end
    
        # case where ends don't intersect
        if (inds_i[1] > inds_j[end])  | (inds_j[1] > inds_i[end])
            return false
        end
    
        return true
    end
end



@everywhere begin
    """Quickly eliminate vectors where the probability of overlapping
        is 0. Returns true if vectors could overlap, false otherwise.
    
    NOTE: assumes indices are sorted.
    UNSAFE: does not verify that vectors are non-zero in length
    """
    @inline function check_overlap_possible_unsafe(
        inds_i::Vector{Int64},
        inds_j::Vector{Int64},
    )
    
        # case where ends don't intersect
        @inbounds if (inds_i[1] > inds_j[end]) | (inds_j[1] > inds_i[end])
            return false
        end
    
        return true
    end
end



"""Calculate the values ```x_i(v)`` for each partition element
V_i.
"""
function get_partition_mass_vector_by_community(
    vec_partition::Vector;
    field_ind::Symbol = :ind,
    field_vec::Symbol = :vec,
    field_weights::Symbol = :weights,
    normalize_weights::Bool = true,
    return_df::Bool = false,
    vec_weights::Union{Vector{Float64}, Nothing} = nothing,
)
    n = length(vec_partition)
    isa(vec_weights, Nothing) && (vec_weights = ones(Float64, n))

    # build the DataFrame for combinations
    df_weights = DataFrame(
        field_ind => 1:n,
        field_vec => vec_partition,
        field_weights => vec_weights,
    )    

    df_grouped = groupby(df_weights, [field_vec])
    
    # normalize the weights? do for balanced partitions
    if normalize_weights
        df_weights = transform(
            df_grouped,
            field_weights => (x -> replace(x/sum(x), NaN => 0.0)) => field_weights,
        )
    end
    
    sort!(df_weights, field_ind, )

    # return only the data frame?
    return_df && (return df_weights)

    
    # get the dictionary
    dict_ind_map = Dict()
    for df in df_grouped
        dict_ind_map[df[1, field_vec]] = sort(df[:, field_ind])
    end

    # set output and return
    out = (df_weights[:, field_weights], dict_ind_map, )
    
    return out
end



"""Retrieve a SharedArray to help speed up calculation of distance. 

# Constructs

```
get_shared_L(comms::Array{Int64}, )
```

##  Function Arguments

`comms` : Array{Int64}
    Array of partitions, long by number of vertices and wide by partition
    
"""
function get_shared_L(
    comms::Array{Int64},
)
    # set to be the maximum number of partitions across all of the partitions
    m = maximum(length.(unique.(eachrow(comms'))))
    array_out = SharedArray(zeros(Float64, m, m), );

    return array_out
end

function get_shared_L(
    args...
)
    # set to be the maximum number of partitions across all of the partitions
    m = 0
    for v in args
        !isa(v, Vector) && continue
        m = max(m, length(unique(v)))
    end

    (m == 0) && @error("No valid vectors found.")

    # build the array
    array_out = SharedArray(zeros(Float64, m, m), );
    
    return array_out
end



"""Get the array used for calculating differences between mass in partitions
"""
function get_shared_zeros(
    n::Int64
)
    # need two columns for each worker
    array_out = SharedArray(zeros(Float64, n, 2*nworkers()), );

    return array_out
end


"""
PRIMARY MODULE
function ....
array_shared_zeros = get_shared_zeros(graph.dims[1], );
array_shared_L = get_shared_L(comms, );


@time construct_total_variation_matrix(
    comms[:, 1], 
    comms[:, 2],
    arr_zeros = array_shared_zeros,
    L = array_shared_L,
    ones(size(comms)[1])
);


inds = findall(x -> ((x < 0.9) & (x > 0.001)), array_shared_L)
"""



"""using JuMP
using HiGHS


n_el_a = length(unique(comms[:, 1]))
n_el_b = length(unique(comms[:, 2]))
L = Matrix(array_shared_L[1:n_el_a, 1:n_el_b]);

mat_ones = ones(size(L));
ones_a = ones(n_el_a;
ones_b = ones(n_el_b);



model = Model(HiGHS.Optimizer)

@variable(model, 0 <= S[1:n_el_a, 1:n_el_b] <= 1);
set_optimizer_attribute(model, "time_limit", 600.0)

# add constraints
@constraint(model, row_stochastic, S*ones_b == ones_a)
@constraint(model, col_stochastic, S'*ones_a == ones_b);
@objective(model, Min, sum(S .* L));
"""





    



