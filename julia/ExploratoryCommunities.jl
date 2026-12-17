"""
# Exported Names

`build_basic_sf_group_design_table`
`build_experimental_design`
`calculate_metric_esi`
`calculate_metric_uom`
`calculate_metrics`
`call_block_target_overlay_fractions`
`get_incomplete_design`
`get_lhc_sample`
`get_lhs_table`
`get_metric_path_from_dict`
`get_target_overlay_metrics`
`get_valid_metrics`


# Information

ExploratoryCommunities allows users to conduct analytises in support of COI identification, including:

    * LHC-driven calibration to target/empirical communities based on different available metrics, which include:
        . Average Overlap Fraction (compares area of overlap of a tile overlayed against a target with the area of the tile, weighting this ratio for all tiles that overlap the target by the fraction of the overlap's area out of the target's total area)
        . Available metrics Effective Splits Index (`:ESI`)  (see [Chen et al. 2021](https://papers.ssrn.com/sol3/papers.cfm?abstract_id=3828800) for more information about `:ESI`)
        . Uncertainty of Membership (`:UOM`) metrics (see [Chen et al. 2021](https://papers.ssrn.com/sol3/papers.cfm?abstract_id=3828800) for more information about `:UOM`)
    * Calculation of `:ESI` and `:UOM` metrics for districting plans against generated COI maps
    * Parameter exploration over community detection and edge weight parameters


"""
#module ExploratoryCommunities

#=
# load required modules
using CensusGeoFunctions
using DataFrames
using COIDataStructures
using Distributed
using iGraphCInterfaces
using LatinHypercubeSampling
using LinearAlgebra
using SharedArrays
using SimilarityFieldObjects
using SimilarityFunctions
using SparseArrays
using SupportFunctions
using SQLFunctions
using SQLite

# export functions and structures
export build_basic_sf_group_design_table
export build_experimental_design
export build_vertex_assignment_table
export calculate_metric_esi
export calculate_metric_uom
export calculate_metrics
export call_block_target_overlay_fractions
export get_design_normed
export get_lhc_sample
export get_lhs_table
export get_metric_path_from_dict
export get_target_overlay_metrics
export get_incomplete_design
export get_valid_metrics
export iterate_design

export DICT_TMP_MATS
=#

##########################
###                    ###
###    BUILD MODULE    ###
###                    ###
##########################

##  SHARE INTERNAL VARIABLES

# chunk size 
CHUNK_SIZE_VAT_DEFAULT = 100

# database tables
DB_TABLE_NAME_DESIGN = "DESIGN"
DB_TABLE_NAME_METRIC = "METRIC"
DB_TABLE_NAME_VAT = "VAT"

# database table prefixes
DB_TABLE_NAME_PREFIX_VAT_CHUNK = "VAT_CHUNK"

# shared fields
FIELD_DESIGN_KEY = :primary_id
FIELD_DISTRICT = :DISTRICT
FIELD_MAP = :MAP

# flags
FLAG_CHUNK_NEW::Symbol = :chunk_new
FLAG_CHUNK_NOT_ATTEMPTED::Symbol = :chunk_not_attempted

#TEMP
DICT_TMP_MATS = Dict()




"""

Build basic design table for similarity field groups: all == 1, then kroenicker delta_{ij} for i, j in 1:n_sf_groups

# Constructors

```
build_basic_sf_group_design_table(
    similarity_fields::SimilarityFields;
    dict_additional_parameters::Union{Dict{Symbol, Tuple}, Nothing} = nothing,
    field_prepend::Union{String, Nothing, Symbol} = nothing,
    n_lhs::Union{Int64, Nothing} = nothing,
)
```

# Function Arguments

- `similarity_fields`: SimilarityFields object containing information on 
    similarity fields and associated groupings

# Keyword Arguments

- `dict_additional_parameters`: dictionary containing groups to sample over. If nothing, does not perform sampling. Must map variables to ranges. Tuple has four elements, taking the form

    `(min, nominal, max, n_lhs)`

- `field_prepend`: string to prepend to output fields by similarity field group
    * If `nothing` (default), uses `similarity_fields.attribute_similarity_fields_group_id.key`
- `n_lhs`: number of LHC samples to use for additional parameters
"""
function build_basic_sf_group_design_table(
    similarity_fields::SimilarityFields;
    dict_additional_parameters::Union{Dict{Symbol, Tuple}, Nothing} = nothing,
    field_prepend::Union{String, Nothing, Symbol} = nothing,
    n_lhs::Union{Int64, Nothing} = nothing,
)
    # some initialization
    all_groups = similarity_fields.attribute_similarity_fields_group_id.key_values
    field_prepend = (
        isa(field_prepend, Nothing) 
        ? String(similarity_fields.attribute_similarity_fields_group_id.key) 
        : String(field_prepend)
    )

    n_lhs = isa(n_lhs, Nothing) ? -1 : n_lhs
    
    # check additional parameters
    params_check = (
        isa(dict_additional_parameters, Nothing) 
        ? [] 
        : collect(keys(dict_additional_parameters))
    )
    vec_params_lhs = Vector{Symbol}()
    vec_params_single_values = Vector{Symbol}()
    
    for k in params_check
        
        # check tuple specification
        tup = get(dict_additional_parameters, k, nothing)
        drop_q = !(length(tup) in [1, 3]) # one indicates a single value, 3 indicates LHS
        
        if !drop_q & (length(tup) == 3)
            min, nominal, max = tup
            
            if n_lhs <= 1
                tup = (nominal, )
                dict_additional_parameters[k] = tup
            else
                # check tuple
                drop_q |= (min > nominal)
                drop_q |= (nominal > max)
                drop_q |= (min > max)
            end
        end
        
        drop_q ? pop!(dict_additional_parameters, k) : nothing
        (!drop_q & (length(tup) == 1)) ? push!(vec_params_single_values, k) : nothing
        (!drop_q & (length(tup) == 3)) ? push!(vec_params_lhs, k) : nothing
    end
    
    # sort
    sort!(vec_params_lhs)
    sort!(vec_params_single_values)
    
    # order
    table_lhs_base = nothing
    
    if (length(vec_params_lhs) > 0) & (n_lhs > 1)

        vec_max_bounds = [
            get(dict_additional_parameters, k, nothing)[3]
            for k in vec_params_lhs
        ]
        vec_min_bounds = [
            get(dict_additional_parameters, k, nothing)[1]
            for k in vec_params_lhs
        ]
        
        # get the lhs base
        table_lhs_base = get_lhs_table(
            n_lhs,
            vec_params_lhs,
            [0.0];
            gen = -1,
            min_val = vec_min_bounds,
            max_val = vec_max_bounds
        )
        
    end
    
    
    # loop over factors to build
    fields = [Symbol("$(field_prepend)_$(x)") for x in all_groups]
    n_groups = length(all_groups)
    
    if !isa(table_lhs_base, Nothing)
        # build output data frames
        m = [
            hcat(
                DataFrame(
                    (k == 1) ? ones(n_lhs, n_groups) : zeros(n_lhs, n_groups),
                    fields
                ),
                table_lhs_base
            )
            for k in 1:(n_groups + 1)
        ]
        
        for k in 2:(n_groups + 1)
            m[k][:, fields[k - 1]] .= 1.0
        end
        
        m = vcat(m...)
    
    else
        m = Matrix(I(length(all_groups)))
        m = vcat(ones(1, length(all_groups)), m)
        m = DataFrame(m, fields)
    end
    
    
    # add any additional factors
    for k in vec_params_single_values
        val = get(dict_additional_parameters, k, nothing)
        if !isa(val, Nothing)
            m[!, k] .= val[1]
        end
    end
    

    # data frame + output dictionary mapping fields to the group
    
    dict_fields_to_group = Dict(zip(fields, all_groups))

    return dict_fields_to_group, m
end



"""

Build an experimental design to use to generate different community 
    configurations.

# Constructors

```
build_experimental_design(
    similarity_fields::SimilarityFields,
    n_lhs::Int64,
    dict_additional_parameters::Dict{Symbol, Tuple},
    vec_frac_at_max::Vector{Float64} = Vector{Float64}([0.0]);
    dict_group_weight_bounds::Union{
        Dict{Int64, Tuple{Float64, Float64}}, 
        Dict{Int64, Tuple{Int64, Int64}}, 
        Nothing
    } = nothing,
    FIELD_DESIGN_KEY::Symbol = FIELD_DESIGN_KEY,
    gen_lhs::Int64 = -1,
)
```

# Function Arguments

- `similarity_fields`: SimilarityFields object containing information on 
    similarity fields and associated groupings
- `n_lhs`: number of lhs samples to generate for each element of 
    `vec_frac_at_max`. Set to 1 to generate none
- `dict_additional_parameters`: dictionary with additional parameters to sample. 
    Takes the following structure:

    ```
    dict_additional_parameters = Dict{Symbol, Tuple}(
        :parameter_1 => (min, nominal, max),
        :parameter_2 => (min, nominal, max),
        ...
    )
    ```

- `vec_frac_at_max`: Vector that specifies the fraction of samples that can meet 
    the maximum allowable value.
    * If [0.0], returns a standard set of trials that vary between 0.0 and 
        `max_val` (Default)
    * A value of [0.0, 0.5] will produce `n` trials for each set (resulting in 
        2n trials);
        * In the first set, E[% of trials == max_bound] = 0 (contained within 
            interval)
        * In the second set, E[% of trials == max_bound] = 50%
    * Entering [1] in the vector will result in a single row with all values at 
        the max

# Keyword Arguments

- `dict_group_weight_bounds`: optional dictionary mapping input groups to 
    sampling bounds.
    * If `Nothing`, defaults to (0.0, 1.0) for all sample groups.
    * Groups not defined in `dict_group_weights` default to (0.0, 1.0)
- `FIELD_DESIGN_KEY`: field to use as the primary key
- `gen_lhs`: integer parameter passed to LHCoptim as `gen = gen_lhs`. If < 1,
    then generates using random LHS.
- `include_basic`: include the basic (one-at-a-time) component?
- `n_lhs_basic`: number of LHS to include in 
    `build_basic_sf_group_design_table()`; guides how many samples are generated
    for fixed-parameters (one-at-a-time)
"""
function build_experimental_design(
    similarity_fields::SimilarityFields,
    n_lhs::Int64,
    dict_additional_parameters::Dict{Symbol, Tuple},
    vec_frac_at_max::Vector{Float64} = Vector{Float64}([0.0]);
    dict_group_weight_bounds::Union{
        Dict{Int64, Tuple{Float64, Float64}}, 
        Dict{Int64, Tuple{Int64, Int64}}, 
        Nothing
    } = nothing,
    FIELD_DESIGN_KEY::Symbol = FIELD_DESIGN_KEY,
    gen_lhs::Int64 = 10,
    include_basic::Bool = true,
    n_lhs_basic::Union{Int64, Nothing} = nothing,
)

    # check input dictionary
    keys_ap_drop = Vector{Symbol}()
    keys_ap_single = Vector{Symbol}()
    for k in keys(dict_additional_parameters)
        tup = dict_additional_parameters[k]

        drop_q = false
        if !isa(tup, Tuple)
            drop_q = true
        elseif (length(tup) == 3)
            drop_q = (tup[2] < tup[1]) | (tup[2] > tup[3]) | (tup[3] < tup[1])
        elseif (length(tup) == 1)
            drop_q = true
            push!(keys_ap_single, k)
        end

        drop_q ? push!(keys_ap_drop, k) : nothing
    end

    keys_ap_keep = setdiff(collect(keys(dict_additional_parameters)), keys_ap_drop)

    # build some maps for the design
    dict_design_fields_to_group, df_design = build_basic_sf_group_design_table(
        similarity_fields;
        dict_additional_parameters = copy(dict_additional_parameters),
        n_lhs = n_lhs_basic,
    )
    fields_ord = names(df_design)
    fields_ord_sym = Symbol.(fields_ord)
    groups_ord = get.((dict_design_fields_to_group, ), fields_ord_sym, 0)

    # initialize weight bounds dictionary
    dict_bounds_min = get(
        similarity_fields.attribute_similarity_fields_group_id.field_maps, 
        "$(similarity_fields.attribute_similarity_fields_group_id.key)_to_weight_range_min", 
        nothing
    )
    dict_bounds_max = get(
        similarity_fields.attribute_similarity_fields_group_id.field_maps, 
        "$(similarity_fields.attribute_similarity_fields_group_id.key)_to_weight_range_max", 
        nothing
    )
    bounds_base = zip(
        get.((dict_bounds_min, ), groups_ord, 0.0),
        get.((dict_bounds_max, ), groups_ord, 1.0)
    ) |> collect
    dict_field_bounds = Dict{Symbol, Tuple{Float64, Float64}}(zip(fields_ord_sym, bounds_base))

    # map the groups to field names and update field bounds
    if !isa(dict_group_weight_bounds, Nothing)
        dict_group_to_design_fields = build_dict_inverse(dict_design_fields_to_group)
        for k in keys(dict_group_weight_bounds)
            fld = get(dict_group_to_design_fields, k, nothing)
            if !isa(fld, Nothing)
                dict_field_bounds[fld] = get(dict_group_weight_bounds, k, nothing)
            end
        end
    end

    # add nominal values and bounds
    for key in sort(keys_ap_keep)
        tup = get(dict_additional_parameters, key, (0.0, 0.5, 1.0))
        # tup = isa(tup, Nothing) ? (0.0, 0.5, 1.0) : tup
        # df_design[!, key] .= tup[2]

        # get bounds and update dictionary and fields
        bounds = (Float64(tup[1]), Float64(tup[3]))
        merge!(dict_field_bounds, Dict(key => bounds))

        key_str = String(key)
        !(key_str in fields_ord) ? push!(fields_ord, key_str) : nothing
    end


    # append the exploratory component HEREHERE
    fields_lhs = [x for x in names(df_design) if !(Symbol(x) in keys_ap_single)]
    fields_lhs = Vector{String}(fields_lhs)

    # get min/max for all sample fields
    vec_min_lhs_bounds, vec_max_lhs_bounds = zip(
        get.((dict_field_bounds, ), Symbol.(fields_lhs), ((0.0, 1.0), ))...
    ) |> collect

    df_design_append = get_lhs_table(
        n_lhs,
        fields_lhs,
        vec_frac_at_max;
        gen = gen_lhs,
        min_val = collect(vec_min_lhs_bounds),
        max_val = collect(vec_max_lhs_bounds)
    )
    
    # add single-valued keys
    for k in keys_ap_single
        val = get(dict_additional_parameters, k, nothing)
        isa(val, Nothing) ? continue : nothing
        df_design_append[!, k] .= val[1]
    end

    df_design = (
        include_basic
        ? vcat(df_design, df_design_append[:, names(df_design)])
        : df_design_append[:, names(df_design)]
    )

    # add the key and order output
    df_design[!, FIELD_DESIGN_KEY] = 0:(nrow(df_design) - 1)
    fields_ord = [[String(FIELD_DESIGN_KEY)]; fields_ord]
    select!(df_design, Symbol.(fields_ord))

    return df_design
end



"""
Build a table that assigns a vertex to a community or district

# Constructs

```
build_vertex_assignment_table(
    graph::SFGraph,
    vec_membership::Vector{Int64},
    geodata::CensusStateGeoDataset,
    district_id_prepend::Symbol;
    n_digits_display_district::Union{Int64, Nothing} = nothing
    field_district::Symbol = :DISTRICT
)
```

# Function Arguments

- `graph`: Graph object to use for finding vertices
- `vec_membership`: vector of vertex membership indices (Int64)
- `geodata`: `CensusStateGeoDataset` used to rename vertex indices
- `df_geo_cw`: Crosswalk used to map different census levels
- `district_id_prepend`: Symbol to prepend to formatted integer indices to name districts


# Keyword Arguments

- `n_digits_display_district`: Number of digits to use to display a district
    * If `nothing`, infers from membership vector
- `field_district`: field name for districts

"""
function build_vertex_assignment_table(
    graph::SFGraph,
    vec_membership::Vector{Int64},
    geodata::CensusStateGeoDataset,
    df_geo_cw::DataFrame,
    district_id_prepend::Symbol;
    n_digits_display_district::Union{Int64, Nothing} = nothing,
    field_district::Symbol = FIELD_DISTRICT,
    sort_by_key_geo::Bool = False,
)

    n_digits_display_district = isa(n_digits_display_district, Nothing) ? Int64(ceil(log(10, maximum(vec_membership)))) : n_digits_display_district

    # build block-assignment file
    df_vat = copy(graph.vertices)
    df_vat[!, field_district] = "$(district_id_prepend)-".*clean_geo_id.(vec_membership, n_digits_display_district);
    df_vat[!, graph.field_vertex_name] = clean_geo_id.(
        df_vat[!, graph.field_vertex_name], 
        geodata.attribute_table_geo_level.field_maps["geo_level_to_fips_code_length"][geodata.geo_level]
    )


    if geodata.geo_level != "block"
        field_extract = Symbol(uppercase("$(geodata.key_geo)_$(geodata.geo_level)"))
        rename!(df_vat, graph.field_vertex_name => field_extract);
        
        df_vat = leftjoin(
            df_geo_cw[:, [geodata.key_geo, field_extract]], 
            df_vat[:, [field_extract, :DISTRICT]], 
            on = [field_extract],
        )
        select!(df_vat, Not([field_extract]))
        

    else
        rename!(df_vat, graph.field_vertex_name => Symbol(geodata.key_geo))
    end

    sort_by_key_geo && sort!(df_vat, [geodata.key_geo])
    select!(df_vat, Not(:vertex_id))

    return df_vat
end



"""
Calculate various metrics across the same "area" inputs (see [Chen et al. 2021](https://papers.ssrn.com/sol3/papers.cfm?abstract_id=3828800) for more information) for multiple input components characterizing a tessellation and targets.

Calls the following functions:
    * `calcalate_metric_esi`
    * `calculate_metric_uom`


# Constructs

```
calculate_metrics(
    df::DataFrame,
    metrics::Vector{Symbol},
    fields_area_overlaying_target::Vector{Symbol},
    fields_area_target::Vector{Symbol},
    field_id_overlay::Symbol,
    field_id_target::Symbol;
    field_appendage::Symbol = :FRAC_SQUARED,
    fields_metric::Union{Vector{Symbol}, Nothing} = nothing
)
```

# Function Arguments
- `df`: input dataframe used to calculate UOM
- `metrics`: metrics to calculate. Acceptable entries include:
`   * `:ESI`: Effective Splits Index
    * `:UOM`: Uncertainty of Membership
- `fields_area_overlaying_target`: fields giving component areas (or other values, such as population) for all components in each target
- `fields_area_target`: fields--with same conceptual ordering as fields_area_overlaying_target--giving areas (or other values, such as population) for each target feature
- `fields_area_tile`: fields--with same conceptual ordering as fields_area_overlaying_target--giving areas (or other values, such as population) for each tile (or district) feature
- `field_id_overlay`: key for overlay features
- `field_id_target`: key for target features


# Keyword Arguments

- `dict_fields_metric`: Dictionary mapping a metric symbol to field names for output metrics in the same order as paired inputs (fields_area_overlaying_target and fields_area_target). If nothing, will prepend applicable metric abbreviation to `fields_area_target`
    * Takes the form of

    ```
    dict_fields_metric = Dict{Symbol, Vector{Symbol}}(
        :ESI => Vector{Symbol}([:esi_output_field_1, :esi_output_field_2...]),
        :UOM => ...
        ...
        :metric => nothing
    )
    ```

    * If the value associated with `:metric` is nothing (i.e., `:metric => nothing`), or the metric `:metric` is not included in dictionary's keys, then it will default to the naming convention default associated with the metric calculation function.

"""
function calculate_metrics(
    df_metric_inputs::DataFrame,
    metrics::Vector{Symbol},
    fields_area_overlaying_target::Vector{Symbol},
    fields_area_target::Vector{Symbol},
    fields_area_tile::Vector{Symbol},
    field_id_overlay::Symbol,
    field_id_target::Symbol;
    dict_fields_metric::Dict{Symbol, Union{Vector{Symbol}, Nothing}} = Dict{Symbol, Union{Vector{Symbol}, Nothing}}()
)

    ##  CALCULATE METRICS AND JOIN ITERATIVELY

    # check metrics
    metrics_clean = get_valid_metrics(metrics)
    isa(metrics_clean, Nothing) ? (return nothing) : nothing
    # initialize output data frame
    df_metrics = nothing

    # Average Area Overlap
    if (:AOTR in metrics_clean)

        fields_metric_aotr = get(dict_fields_metric, :AOTR, nothing)

        df_esi = calculate_metric_aotr(
            df_metric_inputs,
            fields_area_overlaying_target,
            fields_area_target,
            fields_area_tile,
            field_id_overlay,
            field_id_target;
            fields_metric = fields_metric_aotr
        )

        #TEMP
        DICT_TMP_MATS["df_metric_inputs"] = df_metric_inputs
        DICT_TMP_MATS["fields_area_overlaying_target"] = fields_area_overlaying_target
        DICT_TMP_MATS["fields_area_target"] = fields_area_target
        DICT_TMP_MATS["fields_area_tile"] = fields_area_tile
        DICT_TMP_MATS["field_id_overlay"] = field_id_overlay
        DICT_TMP_MATS["field_id_target"] = field_id_target
        DICT_TMP_MATS["fields_metric_aotr"] = fields_metric_aotr

        df_metrics = isa(df_metrics, Nothing) ? df_esi : df_metrics
    end

    # Effective Splits Index
    if (:ESI in metrics_clean)

        fields_metric_esi = get(dict_fields_metric, :ESI, nothing)

        df_esi = calculate_metric_esi(
            df_metric_inputs,
            fields_area_overlaying_target,
            fields_area_target,
            field_id_overlay,
            field_id_target;
            fields_metric = fields_metric_esi
        )

        df_metrics = isa(df_metrics, Nothing) ? df_esi : innerjoin(df_metrics, df_esi, on = [field_id_target])
    end

    # Uncertainty of Membership
    if (:UOM in metrics_clean)
        fields_metric_uom = get(dict_fields_metric, :UOM, nothing)

        df_uom = calculate_metric_uom(
            df_metric_inputs,
            fields_area_overlaying_target,
            fields_area_target,
            field_id_overlay,
            field_id_target;
            fields_metric = fields_metric_uom
        )

        df_metrics = isa(df_metrics, Nothing) ? df_uom : innerjoin(df_metrics, df_uom, on = [field_id_target])
    end

    return df_metrics
end



"""
Calculate the Average Overlap Target Ratio (AORT) metric for multiple input
    components characterizing a tessellation and targets.

# Constructs

```
calculate_metric_aotr(
    df::DataFrame,
    fields_area_overlaying_target::Vector{Symbol},
    fields_area_target::Vector{Symbol},
    fields_area_tile::Vector{Symbol},
    field_id_overlay::Symbol,
    field_id_target::Symbol;
    field_appendage::Symbol = :WEIGHTED_RATIO,
    fields_metric::Union{Vector{Symbol}, Nothing} = nothing
)
```

# Function Arguments
- `df`: input dataframe used to calculate AOTR
- `fields_area_overlaying_target`: fields giving component areas (or other
    values, such as population) for all components in each target
- `fields_area_target`: fields--with same conceptual ordering as
    fields_area_overlaying_target--giving areas (or other values, such as
    population) for each target feature
- `fields_area_tile`: fields--with same conceptual ordering as
    fields_area_overlaying_target--giving areas (or other values, such as
    population) for each tile (or district) feature
- `field_id_overlay`: key for overlay features
- `field_id_target`: key for target features


# Keyword Arguments

- `field_appendage`: Internal use variable for intermediate calculations. Should
    only be changed from `:WEIGHTED_RATIO` if known conflicts exist with other
    fields.
- `fields_metric`: Field names for output metrics in the same order as paired
    inputs (fields_area_overlaying_target and fields_area_target). If nothing,
    will prepend `ESI_` to `fields_area_target`

"""
function calculate_metric_aotr(
    df::DataFrame,
    fields_area_overlaying_target::Vector{Symbol},
    fields_area_target::Vector{Symbol},
    fields_area_tile::Vector{Symbol},
    field_id_overlay::Symbol,
    field_id_target::Symbol;
    field_appendage::Symbol = :WEIGHTED_RATIO,
    fields_metric::Union{Vector{Symbol}, Nothing} = nothing
)
    # check field specifiations
    field_metric_prepend = "AOTR_"
    fields_metric = isa(fields_metric, Nothing) ? Symbol.(field_metric_prepend.*(String.(fields_area_target))) : fields_metric
    if !(length(Set([length(fields_area_overlaying_target), length(fields_area_target), length(fields_metric)])) == 1)
        @error("Error in calculate_esi: invalid specification of fields_area_overlaying_target, fields_area_target, and fields_metric. These inputs should all have the same length. Check input vectors.")
        return nothing
    end

    # get base components
    mat_area_components = Array(df[:, fields_area_overlaying_target])
    mat_area_target = Array(df[:, fields_area_target])
    mat_area_tile = Array(df[:, fields_area_tile])
    # mat_fracs_target gives summation weights (over each tile that intersects that target), while mat_ratios_tile gives the measure, the ratio of each intersecting tile to the target.
    # note that this metric makes sense only when combined with others, like ESI/UOM
    mat_fracs_target = mat_area_components./mat_area_target
    mat_ratios_tile = mat_area_tile./mat_area_target

    # set new fields, build a dictionary mapping, and build a dataframe
    fields_new = Symbol.(String.(fields_area_overlaying_target).*"_$(field_appendage)")
    df_agg = copy(df[!, [field_id_target]])
    df_agg = hcat(df_agg, DataFrame(mat_fracs_target.*mat_ratios_tile, fields_metric))

    # aggregate and calculate final metric
    df_agg = aggregate_df_by_grouping(df_agg, fields_metric)
    select!(df_agg, [[field_id_target]; fields_metric])

    return df_agg
end



"""
Calculate the Effective Splits Index metric (see [Chen et al. 2021](
    https://papers.ssrn.com/sol3/papers.cfm?abstract_id=3828800) for more 
    information) for multiple input components characterizing a tessellation and 
    targets.

# Constructs

```
calculate_metric_esi(
    df::DataFrame,
    fields_area_overlaying_target::Vector{Symbol},
    fields_area_target::Vector{Symbol},
    field_id_overlay::Symbol,
    field_id_target::Symbol;
    field_appendage::Symbol = :FRAC_SQUARED,
    fields_metric::Union{Vector{Symbol}, Nothing} = nothing
)
```

# Function Arguments
- `df`: input dataframe used to calculate ESI
- `fields_area_overlaying_target`: fields giving component areas (or other
    values, such as population) for all components in each target
- `fields_area_target`: fields--with same conceptual ordering as
    fields_area_overlaying_target--giving measures for each target feature
- `field_id_overlay`: key for overlay features
- `field_id_target`: key for target features


# Keyword Arguments

- `field_appendage`: Internal use variable for intermediate calculations. Should
    only be changed from `:FRAC_SQUARED` if known conflicts exist with other
    fields.
- `field_metric_prepend`: prependage to measure field name that is added to
    metric output fields
- `fields_metric`: Field names for output metrics in the same order as paired
    inputs (fields_area_overlaying_target and fields_area_target). If nothing,
    will prepend `ESI_` to `fields_area_target`
"""
function calculate_metric_esi(
    df::DataFrame,
    fields_area_overlaying_target::Vector{Symbol},
    fields_area_target::Vector{Symbol},
    field_id_overlay::Symbol,
    field_id_target::Symbol;
    field_appendage::Symbol = :FRAC_SQUARED,
    fields_metric::Union{Vector{Symbol}, Nothing} = nothing,
    field_metric_prepend::String = "ESI_",
)
    # check field specifiations
    fields_metric = isa(fields_metric, Nothing) ? Symbol.(field_metric_prepend.*(String.(fields_area_target))) : fields_metric
    if !(length(Set([length(fields_area_overlaying_target), length(fields_area_target), length(fields_metric)])) == 1)
        @error("Error in calculate_esi: invalid specification of fields_area_overlaying_target, fields_area_target, and fields_metric. These inputs should all have the same length. Check input vectors.")
        return nothing
    end

    # get base components
    mat_area_components = Array(df[:, fields_area_overlaying_target])
    mat_area_target = Array(df[:, fields_area_target])
    mat_fracs = mat_area_components./mat_area_target

    # set new fields, build a dictionary mapping, and build a dataframe
    fields_new = Symbol.(String.(fields_area_overlaying_target).*"_$(field_appendage)")
    df_agg = copy(df[!, [field_id_target]])
    df_agg = hcat(df_agg, DataFrame(mat_fracs.^2, fields_new))

    # aggregate and calculate final metric
    df_agg = aggregate_df_by_grouping(df_agg, fields_new)
    mat_metric = Array(1 ./df_agg[:, fields_new] .- 1)
    df_agg = hcat(df_agg, DataFrame(mat_metric, fields_metric))
    select!(df_agg, [[field_id_target]; fields_metric])

    return df_agg
end



"""
Calculate the Uncertainty of Membership metric (see [Chen et al. 2021](https://papers.ssrn.com/sol3/papers.cfm?abstract_id=3828800) for more information) for multiple input components characterizing a tessellation and targets.

# Constructs

```
calculate_metric_uom(
    df::DataFrame,
    fields_area_overlaying_target::Vector{Symbol},
    fields_area_target::Vector{Symbol},
    field_id_overlay::Symbol,
    field_id_target::Symbol;
    field_appendage::Symbol = :FRAC_SQUARED,
    fields_metric::Union{Vector{Symbol}, Nothing} = nothing
)
```


# Function Arguments
- `df`: input dataframe used to calculate UOM
- `fields_area_overlaying_target`: fields giving component areas (or other
    values, such as population) for all components in each target
- `fields_area_target`: fields--with same conceptual ordering as
    fields_area_overlaying_target--giving areas (or other values, such as
    population) for each target feature
- `field_id_overlay`: key for overlay features
- `field_id_target`: key for target features


# Keyword Arguments

- `field_appendage`: Internal use variable for intermediate calculations. Should
    only be changed from `:UNCERTAINTY_BIT` if known conflicts exist with other
    fields.
- `fields_metric`: Field names for output metrics in the same order as paired
    inputs (fields_area_overlaying_target and fields_area_target). If nothing,
    will prepend `UOM_` to `fields_area_target`

"""
function calculate_metric_uom(
    df::DataFrame,
    fields_area_overlaying_target::Vector{Symbol},
    fields_area_target::Vector{Symbol},
    field_id_overlay::Symbol,
    field_id_target::Symbol;
    field_appendage::Symbol = :UNCERTAINTY_BIT,
    fields_metric::Union{Vector{Symbol}, Nothing} = nothing
)
    # check field specifiations
    field_metric_prepend = "UOM_"
    fields_metric = isa(fields_metric, Nothing) ? Symbol.(field_metric_prepend.*(String.(fields_area_target))) : fields_metric
    if !(length(Set([length(fields_area_overlaying_target), length(fields_area_target), length(fields_metric)])) == 1)
        @error("Error in calculate_esi: invalid specification of fields_area_overlaying_target, fields_area_target, and fields_metric. These inputs should all have the same length. Check input vectors.")
        return nothing
    end

    # get base components
    mat_area_components = Array(df[:, fields_area_overlaying_target])
    mat_area_target = Array(df[:, fields_area_target])
    mat_fracs = mat_area_components./mat_area_target
    mat_log = log.((2, ), mat_fracs)
    # get components and replace NaNs with 0 (occur with near-0 areas)
    mat_log_components = replace(-1*mat_fracs.*mat_log, NaN => 0.0)

    # set new fields, build a dictionary mapping, and build a dataframe
    fields_new = Symbol.(String.(fields_area_overlaying_target).*"_$(field_appendage)")
    df_agg = copy(df[!, [field_id_target]])
    df_agg = hcat(df_agg, DataFrame(mat_log_components, fields_metric))

    # aggregate and calculate final metric
    df_agg = aggregate_df_by_grouping(df_agg, fields_metric)
    select!(df_agg, [[field_id_target]; fields_metric])

    return df_agg
end



"""
Call Python to calculate Census tessellation overlays and fraction of each tile
    within a given target (targets may be COIs)

# Constructs

```
call_block_target_overlay_fractions(
    geodata::CensusStateGeoDataset,
    dir_py::String,
    dir_shp::String,
    fp_out::Union{String, Nothing},
    fp_targets::Union{String, Nothing},
    key_targets::Symbol;
    fn_py::String = "get_tessellation_target_overlays.py",
    geo_level_tessellation::String = "block",
    projection_crs_areas::Union{String, Nothing} = nothing,
    read_existing_output::Bool = false
)
```

# Function Arguments

- `geodata`: `CensusStateGeoDataset` describing a state
- `dir_py`: location of python script fn_py to call
- `dir_shp`: download location for shapefiles and Census data
- `fp_out`: file path to save output to
- `fp_targets`: file path of geo data containing target features
- `key_target`: field in fp_targets dataset containing the key to identify
    target features

# Keyword Arguments

- `fn_py`: name of python script used to generate tessellation/target overlays
- `geo_level_tessellation`: Census geo level (tessellation) to use to calculate
    overlays
    * `"block"`
    * `"block_group"`
    * `"tract"`
- `projection_crs_areas`: optional string to pass to Python for calculating
    areas. If `nothing`, defaults to python default.
- `read_existing_output`: set to `true` to read data from the file at `fp_out`
    if it already exists. Default is `false`
"""
function call_block_target_overlay_fractions(
    geodata::CensusStateGeoDataset,
    dir_py::String,
    dir_shp::String,
    fp_out::Union{String, Nothing},
    fp_targets::Union{String, Nothing},
    key_targets::Symbol;
    field_geoid_output::Union{Symbol, Nothing} = nothing,
    fn_py::String = "get_tessellation_target_overlays.py",
    geo_level_tessellation::String = "block",
    projection_crs_areas::Union{String, Nothing} = nothing,
    read_existing_output::Bool = false
)

    ##  CHECKS

    # script location
    fp_script = check_path(joinpath(dir_py, fn_py), false)
    if fp_script == ""
        @error("Error in get_block_target_overlay_fractions: Path to python script $(fp_script) not found.")
        return nothing
    end

    # output path
    dir_out = dirname(fp_out)
    ispath(dir_out) ? nothing : mkdir(dir_out)

    # set file path for areas (based on tessellation_overlays.py)
    fp_out_areas = replace(fp_out, ".csv" => "_tessellation_areas.csv")

    # datatype dictionary - ensure that geoid is set to a string
    field_geoid_output = isa(field_geoid_output, Nothing) ? geodata.key_geo_by_year : field_geoid_output
    dict_dtype = Dict{Symbol, DataType}(field_geoid_output => String)

    if read_existing_output & ispath(fp_out) & ispath(fp_out_areas)
        df_return = read_csv(fp_out, true; dtypes = dict_dtype)
        df_return_areas = read_csv(fp_out_areas, true; dtypes = dict_dtype)

        return df_return, df_return_areas
    end

    # target path
    fp_targets = check_path(fp_targets, false)
    valid_geodata_extensions = [".geojson", ".shp"]

    if fp_targets == ""
        @error("Error in get_block_target_overlay_fractions: Path to target feature geo data $(fp_targets) not found.")
        return nothing

    elseif !any(endswith.((fp_targets, ), valid_geodata_extensions))
        valid_vals = print_valid_values(valid_geodata_extensions)
        @error("Error in get_block_target_overlay_fractions: Invalid target geo data type found in target features file $(basename(fp_targets)). Valid values are $(valid_vals).")
        return nothing

    end

    # geodata and level specification
    check_valid_values!([geo_level_tessellation], collect(keys(geodata.dict_geo_repl)))
    if geodata.geo_level == geo_level_tessellation
        geodata_tmp = geodata
    else
        # use block-level
        geodata_tmp = CensusStateGeoDataset(
            geodata.state_abv,
            geodata.census_year,
            geo_level_tessellation,
            geodata.df_census_reference,
            geodata.attribute_table_geo_level
        )
    end


    ##  GET PATHS AND EXECUTE

    # get tessellation data
    fp_tessellation = geodata_tmp.get_state_data!(:tiger_line, dir_shp)
    fp_tessellation = joinpath(fp_tessellation, "$(geodata.filename_tigerline_base).shp")

    # setup projection string
    proj_str = isa(projection_crs_areas, Nothing) ? "" : " --projection-area $(projection_crs_areas)"
    # get command
    comm = `python "$(fp_script)" --path-tessellation "$(fp_tessellation)" --path-targets "$(fp_targets)" --path-output "$(fp_out)" --field-key-targets $(key_targets) --field-key-tessellation "$(geodata_tmp.key_geo_by_year)"$(proj_str)`
    df_return = nothing

    @info("Trying to run command $(comm)...")
    try
        ret = run(comm)
        @info("Command successfully executed with return value `$(ret)`. Reading output files...")
        df_return = read_csv(fp_out, true; dtypes = dict_dtype)
        df_return_areas = read_csv(fp_out_areas, true; dtypes = dict_dtype)
    catch e
        @error("Error executing $(basename(fp_script)) in get_block_target_overlay_fractions--Python returned the following error:\n\t$(e)")
    end

    return df_return, df_return_areas
end



"""Get the chunk index associated with a VAT Chunk table. Returns nothing if no
    valid index is found (integer)

```
get_chunk_from_vat_chunk_name(
    chunk_name::String,
)
```

```
get_chunk_from_vat_chunk_name(
    chunk_name::Symbol,
)
```

Inverse of get_vat_chunk_name()
"""
function get_chunk_from_vat_chunk_name(
    chunk_name::String,
)
    out = tryparse(Int64, split(chunk_name, "_")[end])
    return out
end

function get_chunk_from_vat_chunk_name(
    chunk_name::Symbol,
)
    out = get_chunk_from_vat_chunk_name(String(chunk_name))
    return out
end



"""
# Information


##  Summary

Get overlay metrics for districts splitting communities


##  Constructs

```
get_comm_district_overlay_metrics(
    df_vat_comm::DataFrame,
    df_vat_district::DataFrame,
    df_vertex_measures::DataFrame,
    graph::SFGraph,
    geo_dataset::CensusStateGeoDataset,
    field_comm::Symbol,
    field_district::Symbol;
    measures::Union{Vector{Symbol}, Nothing} = nothing,
    suffix_comms::Symbol = :COMM,
    suffix_districts::Symbol = :DISTRICT,
)
```


# Arguments and Returns

##  Function Arguments

`df_vat_comms` : DataFrame
    DataFrame, long by vertex in the base tessellation (e.g., blocks), used to assign 
    vertices to communities
`df_vat_districts` : DataFrame
    DataFrame, long by vertex in the base tessellation (e.g., blocks), used to assign 
    vertices to districts
`df_vertex_measures` : DataFrame
    DataFrame, long by vertex in the base tessellation (e.g., blocks), mapping each
    vertex to an associated measure value
`graph` : SFGraph
    SFGraph storing information on vertices
`geo_dataset` : CensusStateGeoDataset
    CensusStateGeoDataset storing fields and other information. Uses key for merging.
`field_comm`: Symbol
    Field in `df_vat_comms` storing the community assignment to evaluate
`field_district`: Symbol
    Field in `df_vat_districts` storing the district assignment to evaluate


##  Keyword Arguments

`measures` : Union{Vector{Symbol}, Nothing}
    Measures to calcuate ESI and UOM for
`suffix_comms` : Symbol
    Suffix for output fields associated with communities
`suffix_districts` : Symbol
    Suffix for output fields associated with districts
"""
function get_comm_district_overlay_metrics(
    df_vat_comm::DataFrame,
    df_vat_district::DataFrame,
    df_vertex_measures::DataFrame,
    graph::SFGraph,
    geo_dataset::CensusStateGeoDataset,
    field_comm::Symbol,
    field_district::Symbol;
    measures::Union{Vector{Symbol}, Nothing} = nothing,
    suffix_comms::Symbol = :COMM,
    suffix_districts::Symbol = :DISTRICT,
)

    ##  INITIALIZATION

    # get measures to calcualte for
    measures = get_measures(
        df_vertex_measures,
        geo_dataset,
        measures,
    )

    # initialize some key components
    df_ov = nothing
    dict_fields_ft = Dict()                     # dictionary of frac_tessellation fields
    dict_fields_overlay = Dict()                # dictionary of overlay measure fields
    df_attribute_comms = nothing                # data frame of community attributes
    df_attribute_districts = nothing            # data frame of district attributes
    

    ##  ITERATE OVER MEASURES

    for measure in measures

        # set fields
        field_ft = Symbol("$(measure)_FRAC_TESSELLATION")
        field_overlay = Symbol("$(measure)_OVERLAY")
        dict_fields_ft[measure] = field_ft
        dict_fields_overlay[measure] = field_overlay
        
        # 
        df_ov_cur, df_comms_cur, df_dists_cur = get_overlay_measure_data_from_vat(
            df_vat_comm,
            df_vat_district, 
            df_vertex_measures,
            graph,
            geo_dataset,
            field_comm,
            field_district,
            measure, 
            field_ft,
            field_overlay;
            suffix_comms = suffix_comms,
            suffix_districts = suffix_districts,
        )

        # update 
        df_ov = isa(df_ov, Nothing) ? df_ov_cur : leftjoin(
            df_ov,
            df_ov_cur;
            on = [field_comm, field_district],
        )

        # update community attributes
        df_attribute_comms = isa(df_attribute_comms, Nothing) ? df_comms_cur : leftjoin(
            df_attribute_comms,
            df_comms_cur;
            on = [field_comm],
        )

        # update district attributes 
        df_attribute_districts = isa(df_attribute_districts, Nothing) ? df_dists_cur : leftjoin(
            df_attribute_districts,
            df_dists_cur;
            on = [field_district]
        )
    
    end


    ##  CALCULATE METRICS

    # order the fields
    fields_overlay = [dict_fields_overlay[x] for x in measures]
    fields_comms = [Symbol("$(x)_$(suffix_comms)") for x in measures]

    """
    df_ov_pop, df_pops_comms, df_pops_dists = get_overlay_measure_data_from_vat(
        df_vat_comm,
        df_baf, 
        df_tessellation_pops,
        graph,
        geo_dataset,
        :x1,
        :District,
        field_pop_total, 
        Symbol("$(field_pop_total)_FRAC_TESSELLATION"),
        Symbol("$(field_pop_total)_OVERLAY"),
    )
    """

    # get ESI and UOM
    df_esi = calculate_metric_esi(
        df_ov,
        fields_overlay,
        fields_comms,
        :dummy,
        field_comm,
    )
    
    df_uom = calculate_metric_uom(
        df_ov,
        fields_overlay,
        fields_comms,
        :dummy,
        field_comm,
    )


    ##  BUILD METRICS
    
    df_metrics = innerjoin(
        df_esi,
        df_uom;
        on = [field_comm],
    );
    
    leftjoin!(
        df_metrics,
        df_attribute_comms,
        on = [field_comm],
    )
    

    return df_metrics
end



"""Get all design keys in a chunk.
"""
function get_design_keys_in_chunk(
    db::SQLite.DB,
    chunk::Int64,
    keys_chunk::Vector,
)
    # retrieve
    vec_avail_runs_in_chunk = sql_get_table(
        db, 
        get_vat_chunk_name(chunk);
        query_append = " limit 0"
    )
    vec_avail_runs_in_chunk = [
        x for x in names(vec_avail_runs_in_chunk) if !(x in string.(keys_chunk))
    ]

    return vec_avail_runs_in_chunk

end



"""
Retrieve subset of a design from an existing metric generation database for 
    design key values that are unfinished.

# Constructs

```
function get_incomplete_design(
    db::SQLite.DB,
    field_design_key::Symbol = $(FIELD_DESIGN_KEY),
    table_name_design::String = $(DB_TABLE_NAME_DESIGN),
    table_name_metric::String = $(DB_TABLE_NAME_METRIC)
)::DataFrame
```

# Function Arguments

- `db`: SQLite database connection to use to check


# Keyword Arguments

- `field_design_key`: primary key for table table_name_design, used to index LHC 
    scenarios in design and metric tables
- `table_name_design`: name of the table in `db` containing the design
- `table_name_metric`: name of the table in `db` containing metrics 

"""
function get_incomplete_design(
    db::SQLite.DB,
    field_design_key::Symbol = FIELD_DESIGN_KEY,
    table_name_design::String = DB_TABLE_NAME_DESIGN,
    table_name_metric::String = DB_TABLE_NAME_METRIC
)::DataFrame

    # check table names
    table_names = sql_list_tables(db)
    if !issubset([table_name_design, table_name_metric], table_names)
        !(table_name_design in table_names) ? @error("Error in get_incomplete_design: table #$(table_name_design) not found in db") : nothing
        !(table_name_metric in table_names) ? @error("Error in get_incomplete_design: table #$(table_name_metric) not found in db") : nothing
        return nothing
    end

    # initialize output and intermediate variables, then try retrieving 
    df_design_red = nothing
    df_primary_ids_check = nothing

    try
        df_primary_ids_check = SQLite.DBInterface.execute(
            db, 
            "select distinct $(field_design_key) from $(table_name_metric);"
        ) |> DataFrame;
    catch e
        @error("Error retrieving primary key $(field_design_key) from $(table_name_metric): $(e)")
    end

    if isa(df_primary_ids_check, DataFrame)
        primary_ids_keep = join(string.(df_primary_ids_check[:, field_design_key]), ", ")
        try
            df_design_red = sql_get_table(
                db,
                table_name_design,
                query_where = "$(field_design_key) not in ($(primary_ids_keep))"
            )
        catch e
            @error("Error retrieving design table $(table_name_design): $(e)")
        end
    end

    return df_design_red
end



"""
# Information

Normalize a design 


# Constructs

```
function get_design_normed(
    df_design::DataFrame,
    fields_renorm::Union{Vector{String}, Vector{Symbol}};
    kwargs...
)
```

##  Function Arguments

- `df_design`: DataFrame containing LHC samples
- `fields_renorm`: fields in `df_design` to normalize

##  Keyword Arguments

- `kwargs`: passed to `get_weight_coefficients()`

"""
function get_design_normed(
    df_design::DataFrame,
    fields_renorm::Union{Vector{String}, Vector{Symbol}};
    kwargs...
)
    
    # get a matrix and coefficients
    mat = Matrix(df_design[:, fields_renorm])
    mat_coeffs = get_weight_coefficients.(
        collect.(eachrow(mat)); 
        return_vector_only = true, 
        kwargs...
    );
    mat_coeffs = hcat(mat_coeffs...);
    
    # normalize
    norm = sum.(eachcol(mat_coeffs));
    norm = collect(transpose(hcat([norm]...)));
    mat_coeffs = collect(transpose(mat_coeffs ./ norm));

    # convert to data frame
    df_design_out = select(df_design, Not(Symbol.(fields_renorm)));
    df_design_out = hcat(
        df_design_out,
        DataFrame(
            mat_coeffs,
            Symbol.(fields_renorm)
        )
    )
    
    return df_design_out

end



"""
Build n x d Latin Hypercube Sample

# Constructs

```
get_lhc_sample(
    n::Int,
    d::Int;
    vec_intervals = nothing,
    gen = 100
)
```

# Function Arguments

- `n`: number of samples
- `d`: number of dimensions

# Keyword Arguments

- `vec_intervals`: vector of length d giving transformation bounds (a, b) for
    each dimension.
- `gen`: number of generations to use for optimal LHS. If gen < 1, uses
    randomLHS

"""
function get_lhc_sample(
    n::Int64,
    d::Int64;
    vec_intervals::Union{Vector{Tuple{Float64, Float64}}, Nothing} = nothing,
    gen::Int64 = 100
)
    vec_default = [(0, 1) for x in 1:d]
    vec_intervals = isa(vec_intervals, Nothing) ? vec_default : vec_intervals
    if length(vec_intervals) != d
        @error("Error in lhs_design: invalid length of vec_intervals $(length(vec_intervals)); the vector should have $(d) elements. Setting to default...")
        vec_intervals = vec_default
    end

    lhs_info = (gen > 1) ? LHCoptim(n, d, gen) : [randomLHC(n, d)]
    scaled_plan = scaleLHC(lhs_info[1], vec_intervals)

    return scaled_plan
end



"""

Get LHS table used in exploring over weights. Allows the specification of a
    multiple "fraction of lhs samples at max" to represent full allocation
    across multiple dimensions

# Constructs

```
get_lhs_table(
    n::Int64,
    var_names::Union{Vector{String}, Vector{Symbol}},
    vec_frac_at_max::Vector{Float64} = Vector{Float64}([0.0]);
    gen: int = 10,
    max_val::Union{Real, Float64, Int64, Vector{Real}, Vector{Float64}, Vector{Int64}} = 1.0,
    min_val::Union{Real, Float64, Int64, Vector{Real}, Vector{Float64}, Vector{Int64}} = 0.0
)
```

# Function Arguments

- `n`: number of samples to generate for each element in vec_frac_at_max
- `var_names`: names of dimensions to generate samples for. Used to name output
    dataframe
- `vec_frac_at_max`: Vector that specifies the fraction of samples that can meet
    the maximum allowable value.
    * If [0.0], returns a standard set of trials that vary between 0.0 and
        `max_val` (Default)
    * A value of [0.0, 0.5] will produce `n` trials for each set (resulting in
        \$2n\$ trials);
        * In the first set, E[% of trials == max_bound] = 0 (contained within
            interval)
        * In the second set, E[% of trials == max_bound] = 50%
    * `Entering` [1] in the vector will result in a single row with all values
        at the max

# Keyword Arguments

- `gen`: number of generations to use in LHCOptim. If gen < 1, uses randomLHC
    instead.
- `max_val`: maximum value for each sample to take.
    * Enter as a number to apply the same upper bound to all dimensions
    * Enter as a vector with the same length as `var_names` to apply a unique
        upper bound to each dimension
- `min_val`: minimum value for each sample to take.
    * Enter as a number to apply the same lower bound to all dimensions
    * Enter as a vector with the same length as `var_names` to apply a unique
        lower bound to each dimension

"""
function get_lhs_table(
    n::Int64,
    var_names::Union{Vector{String}, Vector{Symbol}},
    vec_frac_at_max::Vector{Float64} = Vector{Float64}([0.0]);
    gen::Int64 = 10,
    max_val::Union{Real, Float64, Int64, Vector{Real}, Vector{Float64}, Vector{Int64}} = 1.0,
    min_val::Union{Real, Float64, Int64, Vector{Real}, Vector{Float64}, Vector{Int64}} = 0.0
)

    d = length(var_names)
    # check min vec
    m_0 = !isa(min_val, Vector) ? min_val*ones(d) : min_val
    if length(m_0) != d
        @info("Note: invalid length $(length(m_0)) of min_val found in get_lhs_table. The vector should have length $(d). Setting equal to first value...")
        m_0 = m_0*ones(d)
    end
    # check max vec
    m_1 = !isa(max_val, Vector) ? max_val*ones(d) : max_val
    if length(m_1) != d
        @info("Note: invalid length $(length(m_1)) of max_val found in get_lhs_table. The vector should have length $(d). Setting equal to first value...")
        m_1 = m_1*ones(d)
    end

    # initialize output matrix and loop to add lhs
    mat_lhs_all = zeros(length(vec_frac_at_max)*n, d)
    for frac_at_max in enumerate(vec_frac_at_max)

        i, frac_at_max = frac_at_max
        frac_at_max = bound_value(frac_at_max, (0.0, 1.0))

        ind = (i - 1)*n
        if frac_at_max < 1

            vec_intervals = collect(zip(m_0, m_1./(1 - frac_at_max)))
            vec_bounds = collect(zip(m_0, m_1))

            # get sample and overwrite
            mat_lhs = get_lhc_sample(n, d; gen = gen, vec_intervals = vec_intervals)
            mat_lhs_all[(ind + 1):(ind + n), :] = bound_value(mat_lhs, vec_bounds)

        elseif frac_at_max == 1
            mat_lhs_all[ind + 1, :] = m_1
        end
    end

    # filter to drop all 0s
    sums_row = sum.(eachrow(mat_lhs_all))
    inds_keep = findall(x -> (x > 0), sums_row)
    mat_lhs_all = mat_lhs_all[inds_keep, :]

    mat_lhs_all = DataFrame(mat_lhs_all, Symbol.(var_names))

    return mat_lhs_all

end



"""Return measures
"""
function get_measures(
    df_vertex_measures::DataFrame,
    geo_dataset::CensusStateGeoDataset,
    measures::Union{Vector{Symbol}, Nothing},
)
    measures = (
        isa(measures, Nothing)
        ? [Symbol(x) for x in names(df_vertex_measures) if Symbol(x) != geo_dataset.key_geo_by_year]
        : measures
    )

    return measures
end



"""
Support function for iterate_design(). Checks the specification of
    dict_return_type

# Constructs

```
get_metric_path_from_dict(
    dict_return_types::Dict{Symbol, Union{String, Nothing}},
    key::Symbol
)
```

# Function Arguments

- `dict_return_types`: dictionary of return types to use in iterate_design
- `key`: key to check in the dictionary

# Returns

Returns a tuple of the form

```
(return_type, fp_write)
```

where:

- `return_type`: type of return. Valid outputs are:
    * `nothing`: returned if invalid key is entered or invalid path/path type is
        entered
    * `CSV`: CSV file
    * `SQLite`: SQLite database path
    * `DataFrame`: in-memory dataframe
- `fp_write`: path to write output to. Valid output types are:
    * `String`: returns path to file if `return_type in [CSV, SQLite]`
    * `Nothing`: returns nothing otherwise
"""
function get_metric_path_from_dict(
    dict_return_types::Dict{Symbol, Union{String, Nothing}},
    key::Symbol
)
    # check specification
    rt_path = get(dict_return_types, key, "")

    if isa(rt_path, String)
        if (rt_path === "")
            return_type = nothing
            fp_write = nothing
        else
            if endswith(rt_path, ".csv")
                return_type = :CSV
            elseif (endswith(rt_path, ".sqlite") | endswith(rt_path, ".db"))
                return_type = :SQLite
            else
                return_type = nothing
            end

            fp_write = isa(return_type, Nothing) ? nothing : rt_path
        end
    else
        return_type = :DataFrame
        fp_write = nothing
    end

    return (return_type, fp_write)
end



"""
# Information


##  Summary

Using vertex assignment assignment tables for communities and districts, create an 
    overlay table for use in calculating metrics. Each row is a unique combination of 
    district and community.

##  Constructs

```
get_overlay_measure_data_from_vat(
    df_vat_comms::DataFrame,
    df_vat_districts::DataFrame,
    df_vertex_measures::DataFrame,
    graph::SFGraph,
    geo_dataset::CensusStateGeoDataset,
    field_comm::Symbol,
    field_district::Symbol,
    field_measure::Symbol,
    field_measure_frac_tessellation::Symbol,
    field_measure_overlay::Symbol;
    suffix_comms::Symbol = :COMM,
    suffix_districts::Symbol = :DISTRICT,
)
```


# Arguments and Returns

##  Function Arguments

`df_vat_comms` : DataFrame
    DataFrame, long by vertex in the base tessellation (e.g., blocks), used to assign 
    vertices to communities
`df_vat_districts` : DataFrame
    DataFrame, long by vertex in the base tessellation (e.g., blocks), used to assign 
    vertices to districts
`df_vertex_measures` : DataFrame
    DataFrame, long by vertex in the base tessellation (e.g., blocks), mapping each
    vertex to an associated measure value
`graph` : SFGraph
    SFGraph storing information on vertices
`geo_dataset` : CensusStateGeoDataset
    CensusStateGeoDataset storing fields and other information. Uses key for merging.
`field_comm`: Symbol
    Field in `df_vat_comms` storing the community assignment to evaluate
`field_district`: Symbol
    Field in `df_vat_districts` storing the district assignment to evaluate
`field_measure` : Symbol
    Field in `df_vertex_measures` storing the measure to use for overlays
`field_measure_frac_tessellation` : Symbol
    *Output* field to use for the fraction of the row's tessellation element (comms) 
    accounted for by the overlay element
`field_measure_overlay` : Symbol
    *Output* field to use for measures associated with overlay elements (i.e.)


##  Keyword Arguments

`suffix_comms` : Symbol
    Suffix for output fields associated with communities
`suffix_districts` : Symbol
    Suffix for output fields associated with districts

"""
function get_overlay_measure_data_from_vat(
    df_vat_comms::DataFrame,
    df_vat_districts::DataFrame,
    df_vertex_measures::DataFrame,
    graph::SFGraph,
    geo_dataset::CensusStateGeoDataset,
    field_comm::Symbol,
    field_district::Symbol,
    field_measure::Symbol,
    field_measure_frac_tessellation::Symbol,
    field_measure_overlay::Symbol;
    suffix_comms::Symbol = :COMM,
    suffix_districts::Symbol = :DISTRICT,
)
    # build the overlay dataframes
    df_overlay = leftjoin(
        df_vertex_measures,
        df_vat_districts;
        on = geo_dataset.key_geo_by_year,
    )

    leftjoin!(
        df_overlay,
        df_vat_comms;
        on = geo_dataset.key_geo_by_year,
    )


    ##  1. GET AREA OF EACH COMMUNITY AND DISTRICT

    # areas of communities
    df_measure_comm = combine(
        groupby(
            select(
                df_overlay, 
                [field_comm, field_measure]
            ),
            [field_comm],
        ),
        field_measure => sum;
        renamecols = false,
    )

    
    field_measure_comms_tmp = Symbol("$(field_measure)_$(suffix_comms)")
    rename!(df_measure_comm, field_measure => field_measure_comms_tmp, )


    # areas of communities
    df_measure_dist = combine(
        groupby(
            select(
                df_overlay, 
                [field_district, field_measure]
            ),
            [field_district],
        ),
        field_measure => sum;
        renamecols = false,
    )

    field_measure_dist_tmp = Symbol("$(field_measure)_$(suffix_districts)")
    rename!(df_measure_dist, field_measure => field_measure_dist_tmp, )
    

    
    ##  2. GET AREA OF EACH COMMUNITY/DISTRICT COMBO

    # area of each overlay
    df_area_cd = combine(
        groupby(
            select(
                df_overlay, 
                [field_district, field_comm, field_measure]
            ),
            [field_comm, field_district],
        ),
        field_measure => sum;
        renamecols = false,
    )


    ##  3. MERGE AND ADD FRAC TESSELLATION
    
    df_overlay_out = leftjoin(
        df_area_cd,
        df_measure_comm;
        on = field_comm,
    )

    df_overlay_out[!, field_measure_frac_tessellation] = df_overlay_out[!, field_measure] ./ df_overlay_out[!, field_measure_comms_tmp]

    #select!(df_overlay_out, Not([field_measure_comms_tmp]), )
    rename!(
        df_overlay_out, 
        field_measure => field_measure_overlay, 
    )

    # merge out
    leftjoin!(
        df_overlay_out,
        df_measure_dist;
        on = field_district,
    )

    """
    ##  RETURN THE OVERLAY AND TESSELLATION AREAS

    rename!(
        df_measure_comm,
        field_measure_comms_tmp => field_measure,
    )
    """

    
    out = (
        df_overlay_out,
        df_measure_comm,
        df_measure_dist,
    )

    return out
end



"""

Calculate metrics for a tessellation district configuration (e.g., Census block
    assignment file) and target polygons (e.g., empirical communities)

# Constructs


# Function Arguments

- `df_districts_by_tiles`: `DataFrame` containing tessellation ids (e.g.,
    `GEOID20`) and district assignments
- `df_population`: `DataFrame` containing tessellation id and population fields
    used to return population-based metrics
- `df_target_tile_overlays`: `DataFrame`
- `df_tessellation_areas`: `DataFrame` containing comparable (same projection
    as `df_target_tile_overlays`) areas for all tessellation elements
- `geodata`: `CensusStateGeoDataset` containing keys and methods for accessing
    data
- `field_id_target`: field used to identify features in the target polygon
    (e.g., unique ID for empirical communities in calibration mode)
- `fields_population`: Vector containing population fields in df_population to
    use to calculate population-based metrics (calculates metric for each field)


# Keyword Arguments

- `field_district`: field in `df_districts_by_tiles` used to identify district
    membership for each tessellation tile
- `field_geoid_area`: GEOID field used in `df_tessellation_areas`. If `nothing`,
    defaults to `geodata.geo_key_by_year`
- `field_geoid_pop`: GEOID field used in `df_population`. If `nothing`, defaults
    to `geodata.geo_key`
- `field_overlay_fraction`: Field used to identify the fraction of each tile
    that lies within the target feature.
- `metrics_return`: Metrics to calculate for districts over targets. See
    [Chen et al. 2022](https://law.stanford.edu/publications/turning-communities-of-interest-into-a-rigorous-standard-for-fair-districting/)
    for more information.
    * `AOTR`: Average Overlap Tile Ratio
    * `:ESI`: Effective Splits Index
    * `:UOM`: Uncertainty of Membership (binary Shannon Entropy)
- `regex_area_overlay`: Regular expression used to identify the area field in
    `df_target_tile_overlays`. This is used to derive area fields in
    `df_target_tile_overlays` and `df_tessellation_areas`.
"""
function get_target_overlay_metrics(
    df_districts_by_tiles::DataFrame,
    df_population::Union{DataFrame, Nothing},
    df_target_tile_overlays::DataFrame,
    df_tessellation_areas::Union{DataFrame, Nothing},
    geodata::CensusStateGeoDataset,
    field_id_target::Symbol,
    fields_population::Vector{Symbol};
    field_district::Symbol = :DISTRICT,
    field_geoid_area::Union{Symbol, Nothing} = nothing,
    field_geoid_pop::Union{Symbol, Nothing} = nothing,
    field_overlay_fraction::Symbol = :FRAC_TESSELLATION,
    metrics_return::Union{Vector{Symbol}, Nothing} = nothing,
    regex_area_overlay::Regex = r"AREA_(.+)_OVERLAY$"
)

    metrics_return = isa(metrics_return, Nothing) ? [:AOTR, :ESI, :UOM] : metrics_return

    ##  CHECKS AND INITIALIZATION

    field_geoid_area = isa(field_geoid_area, Nothing) ? geodata.key_geo_by_year : field_geoid_area
    field_geoid_pop = isa(field_geoid_pop, Nothing) ? geodata.key_geo : field_geoid_pop
    field_area_overlay, projection_name = get_match_field_from_df_columns(df_target_tile_overlays, regex_area_overlay)
    field_area_base = Symbol("AREA_$(projection_name)")
    field_area_overlay = Symbol(field_area_overlay)

    # include population/areas?
    include_area_q = isa(df_tessellation_areas, DataFrame)
    include_pop_q = isa(df_population, DataFrame)
    # initialize fields used for metrics and check metrics
    fields_for_metrics = Vector{Symbol}([])
    metrics_clean = get_valid_metrics(metrics_return)
    isa(metrics_clean, Nothing) ? (return nothing) : nothing

    # clean area dataframe
    df_metric_components = nothing
    if include_area_q
        fields_ext_area = [field_geoid_area, field_area_base]
        check_fields!(df_tessellation_areas, fields_ext_area)
        df_area = rename(select(df_tessellation_areas, fields_ext_area), field_geoid_area => geodata.key_geo)

        df_metric_components = isa(df_metric_components, Nothing) ? df_area : innerjoin(df_metric_components, df_area, on = [geodata.key_geo])
        fields_for_metrics = [fields_for_metrics; [field_area_base]]
    end

    # population dataframe
    if include_pop_q
        fields_ext_pops = [[field_geoid_pop]; fields_population]
        check_fields!(df_population, fields_ext_pops)
        df_pops = rename(select(df_population, fields_ext_pops), field_geoid_pop => geodata.key_geo)

        df_metric_components = isa(df_metric_components, Nothing) ? df_pops : innerjoin(df_metric_components, df_pops, on = [geodata.key_geo])
        fields_for_metrics = [fields_for_metrics; fields_population]
    end

    # return nothing if pop&area are missing
    if isa(df_metric_components, Nothing)
        @info("Error in get_target_overlay_metrics: no valid population or area entries found. Returning nothing.")
        return nothing
    end


    ##  BUILD DATASETS USED TO CALCULATE METRICS

    # start with general analysis data
    df_analysis = innerjoin(
        rename(df_target_tile_overlays, geodata.key_geo_by_year => geodata.key_geo),
        df_districts_by_tiles[:, [geodata.key_geo, :DISTRICT]],
        on = [geodata.key_geo]
    )
    # add population and area
    df_analysis = leftjoin(df_analysis, df_metric_components, on = [geodata.key_geo])
    df_analysis = coalesce(df_analysis, 0)


    ##  BUILD DISTRICT ATTRIBUTE TABLE AND MERGE BACK IN

    df_attributes_district = Set(df_districts_by_tiles[:, field_district])
    df_attributes_district = filter(x -> (x[field_district] in df_attributes_district), df_districts_by_tiles)
    df_attributes_district = leftjoin(df_attributes_district, df_metric_components, on = [geodata.key_geo])
    df_attributes_district = coalesce(df_attributes_district, 0)
    select!(df_attributes_district, Not(geodata.key_geo))
    # aggregate and merge back into analytical data frame
    df_attributes_district = aggregate_df_by_grouping(df_attributes_district, fields_for_metrics; field_append = field_district)
    leftjoin!(df_analysis, df_attributes_district, on = [field_district])


    ##  CALCULATE ESTIMATED TOTALS IN TARGET POLYGONS, DISTRICT POLYGONS, AND IN EACH TARGET/DISTRICT COMBINATION

    # field names for by target (totals across target features) and by district in target (each overlay component)
    dict_rnm_district_totals = Dict{Symbol, Symbol}()
    dict_rnm_targ_totals = Dict{Symbol, Symbol}()
    dict_rnm_targ_totals_by_district = Dict{Symbol, Symbol}()
    fields_metric_by_district = Vector{Symbol}([])
    fields_metric_by_target = Vector{Symbol}([])
    fields_metric_by_district_in_target = Vector{Symbol}([])
    # initialize output names - explicity about dict type specifically for "calculate_metrics"
    dict_fields_metric = Dict{Symbol, Union{Nothing, Vector{Symbol}}}([(x, Vector{Symbol}([])) for x in metrics_clean])

    # do some field/dictionary building
    for field in fields_for_metrics
        field_new = Symbol("$(field)_IN_TARGET")
        df_analysis[!, field_new] = collect(df_analysis[!, field]).*collect(df_analysis[!, field_overlay_fraction])
        #update some renaming dictionaries
        field_district_totals = Symbol("$(field)_DISTRICT")
        dict_rnm_district_totals[field_district_totals] = Symbol("$(field)_BY_DISTRICT")

        dict_rnm_targ_totals[field_new] = Symbol("$(field)_BY_TARGET")
        dict_rnm_targ_totals_by_district[field_new] = Symbol("$(field)_BY_DISTRICT_IN_TARGET")
        for k in keys(dict_fields_metric)
            push!(dict_fields_metric[k], Symbol("$(k)_$(field)"))
        end
        # push to other ordered lists
        push!(fields_metric_by_district, dict_rnm_district_totals[field_district_totals])
        push!(fields_metric_by_target, dict_rnm_targ_totals[field_new])
        push!(fields_metric_by_district_in_target, dict_rnm_targ_totals_by_district[field_new])
    end


    ##  DO AGGREGATEIONS

    # aggregate by district
    df_totals_by_district = unique(
        df_analysis[:, [[field_district]; collect(keys(dict_rnm_district_totals))]]
    )
    rename!(df_totals_by_district, dict_rnm_district_totals)

    # aggregate by target
    fields_agg = collect(keys(dict_rnm_targ_totals))
    df_totals_by_target = aggregate_df_by_grouping(
        df_analysis[:, [[field_id_target]; fields_agg]],
        fields_agg
    )
    rename!(df_totals_by_target, dict_rnm_targ_totals)

    # aggregate by target/district
    df_totals_by_target_district = aggregate_df_by_grouping(
        df_analysis[:, [[field_id_target, field_district]; collect(keys(dict_rnm_targ_totals))]],
        collect(keys(dict_rnm_targ_totals))
    )
    rename!(df_totals_by_target_district, dict_rnm_targ_totals_by_district)


    ##  GET METRICS

    df_metric_inputs = leftjoin(df_totals_by_target_district, df_totals_by_district, on = [field_district])
    leftjoin!(df_metric_inputs, df_totals_by_target, on = [field_id_target])
    #HEREHERE
    #global df_mi
    #df_mi = df_metric_inputs

    df_metrics = calculate_metrics(
        df_metric_inputs,
        metrics_return,
        fields_metric_by_district_in_target,
        fields_metric_by_target,
        fields_metric_by_district,
        field_district,
        field_id_target;
        dict_fields_metric = dict_fields_metric
    )

    return df_metrics
end



"""
Get valid metric specifications

# Constructs

```
get_valid_metrics(
    metrics::Vector{Symbol};
    valid_metrics::Vector{Symbol} = [:AOTR, :ESI, :UOM]
)
```


# Function Arguments

- `metrics`: vector of symbolic metric names to return


# Keyword Arguments

- `valid_metrics`: vector of valid metrics. Defaults are
    * `AOTR`: Average Overlap Tile Ratio (gives area ratio of area of tile
        overlap with target to area of tile weighted by the tile overlap area
        as a fraciton of the target's total area)
    * `ESI`: Effective Split Index (see [Chen et al. 2021](https://law.stanford.edu/publications/turning-communities-of-interest-into-a-rigorous-standard-for-fair-districting/)
    * `UOM`: Uncertainty of Membership (see [Chen et al. 2021](https://law.stanford.edu/publications/turning-communities-of-interest-into-a-rigorous-standard-for-fair-districting/)

"""
function get_valid_metrics(
    metrics::Vector{Symbol};
    valid_metrics::Vector{Symbol} = [:AOTR, :ESI, :UOM]
)

    metrics_clean = Symbol.(uppercase.(string.(metrics)))
    metrics_drop = Set([x for x in metrics_clean if !(x in valid_metrics)])
    metrics_clean = [x for x in valid_metrics if x in metrics_clean]

    if length(metrics_drop) > 0
        vals_invalid = print_valid_values(metrics_drop)
        @info("Invalid metrics $(vals_invalid) specified in calculate_metrics. Dropping...")
    end
    if length(metrics_clean) == 0
        @info("No valid metrics in calculate_metrics. Returning nothing.")
        return nothing
    else
        return metrics_clean
    end
end



"""Get the name associated with a chunk index.

```
get_vat_chunk_name(
    chunk::Int64,
)
```
"""
function get_vat_chunk_name(
    chunk::Int64,
)
    out = "$(DB_TABLE_NAME_PREFIX_VAT_CHUNK)_$(chunk)"
    return out
end



"""Get chunks available for iteration.

Returns a Vector of chunks avail. If return_dictionary == true, returns a 
    tuple of the form

    (
        chunks_avail,
        dict_pid_to_chunk,
    )
"""
function get_vat_chunk_indices(
    db::SQLite.DB,
    geodata::CensusStateGeoDataset;
    return_dictionary::Bool = false,
    kwargs...
)
    # run get_vat_chunks and sort on values
    (
        _,
        dict_pid_to_chunk,
        _,
        _,
    ) = get_vat_chunks(
        db,
        geodata;
        load_chunk = false,
        kwargs...
    )
    
    # get available chunks and set output
    chunks_avail = sort(unique(values(dict_pid_to_chunk)))
    out = return_dictionary ? (chunks_avail, dict_pid_to_chunk, ) : chunks_avail

    return out
end



"""Get all available VAT Chunks. Chunks are specificied by primary_id


Returns a tuple of the following form:

    (
        df_chunk,           # Optional DataFrame storing the target chunk to write to.
                            #     Returns flag_new if a new chunk is required. Otherwise,
                            #     returns the target df_chunk to write to if load_chunk and
                            #     flag_no_attempt otherwise.
        dict_pid_to_chunk,

        nm,                 # Name of CHUNK table to write to
                            #
        vec_pids_in_table,  # All primary ids in the current (returned chunk table)
        
    
    )
"""
function get_vat_chunks(
    db::SQLite.DB,
    geodata::CensusStateGeoDataset;
    chunk_size::Int64 = CHUNK_SIZE_VAT_DEFAULT,
    fields_ignore_header::Union{Vector{String}, Vector{Symbol}, Nothing} = nothing,
    flag_new_chunk::Symbol = FLAG_CHUNK_NEW,
    flag_no_chunk_attempt::Symbol = FLAG_CHUNK_NOT_ATTEMPTED,
    ind_base::Int64 = 1,
    load_chunk::Bool = true,
    max_ind::Int64 = 1000, 
    query_keywords...
)
    # get the tables
    tables = sql_list_tables(db)

    # initialize
    chunk_in_tables = false
    ind = ind_base
    keep_going = true
    table_full = false


    ##  GET CHUNK INDEX

    # init primary_id to chunk map and fields that are not needed for index
    dict_pid_to_chunk = Dict{String, Int64}()
    fields_ignore_header = !isa(fields_ignore_header, Nothing) ? String.(fields_ignore_header) : [string(geodata.key_geo)]
    nm = nothing
    vec_pids_in_table = nothing
    
    while (ind <= max_ind) & keep_going
        
        nm = get_vat_chunk_name(ind)
        chunk_in_tables = (nm in tables)
        vec_pids_in_table = [] # reset
        
        keep_going &= chunk_in_tables
        !keep_going && break

        
        ##  THINGS TO DO IF THE TABLE ALREADY EXISTS
        
        # get 1 row so that the header can be retrived
        df_header = sql_get_table(
            db,
            nm;
            query_append = " limit 1",
        )
        
        # update primary_id to chunk map 
        vec_pids_in_table = [x for x in names(df_header) if !(x in fields_ignore_header)]
        merge!(
            dict_pid_to_chunk, 
            Dict{String, Int64}(
                (x, ind) for x in names(df_header) if (x in vec_pids_in_table)
            )
        )

        # 
        table_full = (length(vec_pids_in_table) >= chunk_size)
        keep_going &= table_full
        ind += 1
    end


    # throw an error if too many tables are found
    (ind > max_ind) && error("TABLE OVERFLOW: too many VAT Chunk tables in connection.")
    ind = !chunk_in_tables ? ind : max(ind - 1, ind_base)
    nm = get_vat_chunk_name(ind)

    # here, the chunk is in the table but not full
    df = flag_new_chunk
    if chunk_in_tables
        df = load_chunk ? sql_get_table(db, nm; query_keywords... ) : flag_no_chunk_attempt
        isa(df, DataFrame) && sort!(df, [geodata.key_geo])
    end

    
    # setup output
    out = (
        df,
        dict_pid_to_chunk,
        nm,
        vec_pids_in_table,
    )

    return out
end



"""Initialize the DataFrame to concatenate to the current VAT Chunk.

- `n_cols`: optional specification of known number of columns to build array for. 
    Overrides other arguments
"""
function initialize_vat_chunk_concatanee(
    df_chunk_cur::Union{DataFrame, Nothing};
    chunk_size::Int64 = CHUNK_SIZE_VAT_DEFAULT,
    fields_ignore_header::Union{Vector{String}, Vector{Symbol}, Nothing} = nothing,
    m::Union{Int64, Nothing} = nothing,
    n_cols::Union{Int64, Nothing} = nothing,
)
     
    ##  INITIALIZATION

    # get sizes; if n_cols is explicit, return
    m = isa(m, Nothing) ? size(df_chunk_cur)[1] : max(m, 1)
    if !isa(n_cols, Nothing)
        array_out = string.(zeros(Int64, m, max(n_cols, 0)))
        return array_out
    end
        

    ##  OTHERWISE, INFER SIZE NEEDED
        
    fields_ignore_header = !isa(fields_ignore_header, Nothing) ? String.(fields_ignore_header) : []
    vec_pids_in_table = [x for x in names(df) if !(x in fields_ignore_header)]

    # verify size
    (length(vec_pids_in_table) >= chunk_size) && return nothing

    # otherwise, spawn array out
    n_remaining = chunk_size - length(vec_pids_in_table)
    array_out = string.(zeros(Int64, m, n_remaining))

    return array_out
end



"""
Iterate over rows of an input data frame `df_design_inputs` to calcuate a graph
    and associated metrics.

# Constructs

```
iterate_design(
    df_design_inputs::DataFrame,
    df_similarity::DataFrame,
    graph::SFGraph,
    similarity_fields::SimilarityFields,
    similarity_function::SimilarityFunction,
    igraph_c_lib::iGraphCLib,
    df_geo_level_crosswalk::DataFrame,
    geodata::CensusStateGeoDataset,
    df_overlay::DataFrame,
    df_tessellation_areas::DataFrame,
    field_target_key::Symbol,
    fields_population::Vector{Symbol},
    dict_return_types::Dict{Symbol, Union{String, Nothing}};
    alpha::Float64 = 0.95,
    append_tables::Bool = false,
    dict_fields_params::Dict{Symbol, Symbol} = Dict{Symbol, Symbol}(:beta => :beta, :gamma => :gamma),
    district_id_prepend::Symbol = :COI,
    FIELD_DESIGN_KEY::Symbol = :primary_id,
    log_norm::Bool = true,
    metrics_return::Vector{Symbol} = nothing,
    n_iterations_leiden::Int64 = -1,
    n_repetitions_leiden::Int64 = 100,
    subset_primary_keys::Union{Vector{Int64}, Nothing} = nothing
)
```

# Function Arguments

###  Graph and Similarity Arguments

- `df_design_inputs`: `DataFrame` containing group weights and parameter values
    for each scenario associated with `FIELD_DESIGN_KEY`
    * **NOTE**: Must include field `FIELD_DESIGN_KEY`
- `df_similarity`: `DataFrame` containing fields used to calculate similarity
    between adjacent tiles
- `graph`: `Graph` object containing vertices and edges
- `similarity_fields`: `SimilarityFields` object used to map information about
    similarity field groups to groups (used to map similarity group weight
    samples from `df_design_inputs`)
- `similarity_function`: `SimilarityFunction` used to calculate similarities
- `igraph_c_lib`: C Library used to call igraph


###  Geographic Arguments

- `df_geo_level_crosswalk`: `DataFrame` containing
- `geodata`: `CensusStateGeoDataset` used to build Block Assignment File


###  Metric Arguments

- `df_overlay`: `DataFrame` of targets used to calculate batch metrics using the
    generated COIs as overlays. See the first output element of
    `call_block_target_overlay_fractions`
- `df_tessellation_areas`: `DataFrame` of areas of tessellation tiles used in
    `df_overlay`. See the second output element of
    `call_block_target_overlay_fractions`
- `field_target_key`: primary key for target elements in `df_overlay`
- `fields_population`: population fields in `df_similarity` to use to calculate
    metrics (in addition to area-based metrics)


###  Output Arguments

- `dict_return_types`: Dictionary mapping desired returns to their type.
    * Valid keys are:
        * `:VAT`: Vertex Assignment Table, or a table long by `:vertex_name` and
            `:FIELD_DESIGN_KEY` that includes the output assignments.
        * `:Metric`: table of output metrics
    * Valid value types are:
        * `String`: If string, assumed to be a file path. Iteration approach
            depends on the
            . `".csv"`: If ending with `.csv`, the iterator will write to a CSV
                file
            . `".sqlite"` or `".db"`: If ending with `.db` or `.sqlite`, the
                iterator will write to an sqlite database in a table named as
                `uppercase(string(key))` (e.g., `:Metric` output is sent to the
                table `METRIC`)
        * `Nothing`: only valid if returning a dataframe

    * Example:

        ```
        Dict{}(
            :Metric => "/Users/username/PATHTOFILE/database.sqlite",
            :VAT => "/Users/username/PATHTOFILE/database.sqlite"
        )
        ```

        will send Metric and Vertex Assignment Table output to the SQLite table
        located at `"/Users/username/PATHTOFILE/database.sqlite"`


# Keyword Arguments

- `alpha`: frequency threshold for
- `append_tables`: If running SQL/CSV for different tables append to existing
    output tables?
- `dict_fields_params`: `Dict` mapping input parameters to the Leiden algorithm
    to associated field names in `df_design_inputs`.
    * If any of the following keys are missing, it is assumed that the keys are
        present as fields in `df_design_inputs`:
        * `:beta` is the field used to assign the randomness parameter in the
        Leiden algorithm
        * `:gamma` is the field used to assign the resolution parameter in the
            Leiden algorithm
- `district_id_prepend`: prepended to each community index in the block
    assignment file
- `FIELD_DESIGN_KEY`: field used as a primary key for iteration scenarios
- `log_norm`: use log-normed lhs samples for setting weights? Increases variance
    of similarity fractions, with some fractions getting closer to 1, but 
    factor distributions are closer to exponential.
- `metrics_return`: metrics to return. If nothing, returns all available. See
    `get_target_overlay_metrics` for more information on available metrics.
- `n_iterations_leiden`: number of iteratios of the Leiden algorithm to execute.
    If < 0, iterates until there is no improvement in the Constant Potts Model
    objective function (default).
- `n_repetitions_leiden`: number of repetitions of the Leiden algorithm to use
- `subset_primary_keys`: optional subset of primary keys contained in
    `df_design_inputs` to run.
    * If `nothing`, all primary key ids are run.
"""
function iterate_design(
    df_design_inputs::DataFrame,
    df_similarity::DataFrame,
    graph::SFGraph,
    similarity_fields::SimilarityFields,
    similarity_function::SimilarityFunction,
    igraph_c_lib::iGraphCLib,
    # geodata function arguments
    df_geo_level_crosswalk::DataFrame,
    geodata::CensusStateGeoDataset,
    # metric function arguments
    df_overlay::DataFrame,
    df_tessellation_areas::DataFrame,
    field_target_key::Symbol,
    fields_population::Vector{Symbol},
    dict_return_types::Dict{Symbol, Union{String, Nothing}};
    # keyword arguments
    alpha::Float64 = 0.99,
    append_tables::Bool = true,
    chunk_size_vat_default::Int64 = CHUNK_SIZE_VAT_DEFAULT,
    dict_fields_params::Dict{Symbol, Symbol} = Dict{Symbol, Symbol}(:beta => :beta, :gamma => :gamma),
    district_id_prepend::Symbol = :COI,
    field_design_key::Symbol = FIELD_DESIGN_KEY,
    log_norm::Bool = true,
    metrics_return::Vector{Symbol} = nothing,
    n_digits_display_district::Union{Int64, Nothing} = nothing,
    n_iterations_leiden::Int64 = -1,
    n_repetitions_leiden::Int64 = 100,
    subset_primary_keys::Union{Vector{Int64}, Nothing} = nothing,
    table_name_design::String = DB_TABLE_NAME_DESIGN,
    write_design::Bool = true,
)

    ##  INITIALIZATION

    # check input dictionary for parameter mapping
    fields_req_design_inputs = Vector{Symbol}()
    for k in [:beta, :gamma]
        dict_fields_params[k] = (k in keys(dict_fields_params)) ? dict_fields_params[k] : k
        push!(fields_req_design_inputs, dict_fields_params[k])
    end
    push!(fields_req_design_inputs, field_design_key)

    # check the design inputs
    try
        check_fields!(df_design_inputs, fields_req_design_inputs)
    catch
        fields_missing = setdiff(fields_req_design_inputs, Symbol.(names(df_design_inputs)))
        fields_missing = print_valid_values(fields_missing)
        @error("Error in iterate_design: required fields $(fields_missing) not found in df_design_inputs. Returning nothing.")
        return nothing
    end


    ##  CHECK RETURN TYPES
    
    rt_metric, fp_metric = get_metric_path_from_dict(dict_return_types, :Metric)
    rt_vat, fp_vat = get_metric_path_from_dict(dict_return_types, :VAT)
    all_return_types = [x for x in keys(dict_return_types) if x in [:Metric, :VAT]]

    # check if paths need to be removed
    isa(fp_metric, String) ? ((ispath(fp_metric) & !append_tables) ? rm(fp_metric) : nothing) : nothing
    isa(fp_vat, String) ? ((ispath(fp_vat) & !append_tables) ? rm(fp_vat) : nothing) : nothing

    # build some maps for the design
    dict_design_fields_to_group, df_design_basic = build_basic_sf_group_design_table(similarity_fields)
    fields_design_group_weights = sort(collect(keys(dict_design_fields_to_group)))
    groups = get.((dict_design_fields_to_group, ), fields_design_group_weights, nothing)

    # prepare design for iteration
    df_iterate = isa(subset_primary_keys, Nothing) ? df_design_inputs : filter(
        x -> (x[field_primary_key] in subset_primary_keys),
        df_design_inputs
    )
    n_iter = nrow(df_iterate)


    ##  INITIALIZE ITERATANDS

    t_start_iteration = time()
    dict_out = Dict{Symbol, Union{Vector{DataFrame}, DataFrame}}()
    dict_out_headers = Dict{Symbol, Union{Nothing, Vector{Symbol}}}(
        zip(all_return_types, [nothing for x in all_return_types])
    )
    
    # initialize any db connections
    dict_dbs = Dict{Symbol, SQLite.DB}()
    db_key_all = :ALL
    db_key_metric = nothing
    db_key_vat = nothing
    keys_write_design_to_sql = []

    if (rt_metric == :SQLite) & (rt_vat == :SQLite) & (fp_metric === fp_vat)
        db_key_metric = db_key_all
        db_key_vat = db_key_all
        dict_dbs[db_key_all] = SQLite.DB(fp_metric)

        push!(keys_write_design_to_sql, db_key_all)
    else
        if rt_metric == :SQLite
            db_key_metric = :Metric
            dict_dbs[db_key_metric] = SQLite.DB(fp_metric)
            push!(keys_write_design_to_sql, db_key_metric)
        end

        if rt_vat == :SQLite
            db_key_vat = :VAT
            dict_dbs[db_key_vat] = SQLite.DB(fp_vat) 
            push!(keys_write_design_to_sql, db_key_vat)
        end
    end


    ##  INITIALIZE DESIGN TABLE IN SQL AND GET VAT CHUNK

    # write design if it doesn't exist
    if write_design
        for key in keys_write_design_to_sql
            sql_create_or_append_table_from_df!(
                get(dict_dbs, key, nothing),
                df_design_inputs,
                table_name_design,
            )
        end
    end

    # initialize some key variables for initializing the VAT chunks
    #
    array_vat_fill = nothing            # array storing VAT chunks
    chunk_ind = nothing                 # chunk index
    df_chunk_vat = nothing              # df storing chunk or a flag defining how to initialize
    df_vat = nothing                    # initialize the current VAT df
    dict_pid_to_chunk = nothing         # dictionary mapping the primary id to the chunk
    i_avf = 1                           # index for iterating over array_vat_fill
    init_df_chunk = false               # initialize a df_chunk?
    n_fill = 0                          # number to fill to in current run
    nm_chunk = nothing                  # name of the chunk table
    vec_pids_in_vat_chunk = nothing     # vector of primary ids in the current chunk
    vec_pids_in_vat_chunk_out = nothing # vector of primary ids (fields) for array_vat_fill

    if :VAT in keys(dict_dbs)
        @info "Retrieving VAT Chunk..."
        (
            df_chunk_vat,
            dict_pid_to_chunk,
            nm_chunk,
            vec_pids_in_vat_chunk,
        ) = get_vat_chunks(
            get(dict_dbs, db_key_vat, nothing),
            geodata;
            chunk_size = chunk_size_vat_default,
            fields_ignore_header = [geodata.key_geo],
            load_chunk = true,
        );
        
        # update some chunk info
        chunk_ind = get_chunk_from_vat_chunk_name(nm_chunk, )
        vec_pids_in_vat_chunk_out = string.(zeros(chunk_size_vat_default))

        # set the string array to fill
        array_vat_fill = initialize_vat_chunk_concatanee(
            nothing;
            chunk_size = chunk_size_vat_default,
            m = graph.dims[1],
            n_cols = chunk_size_vat_default,
        )

        # initialize a new df? + number of columns to fill before starting new chunk
        init_df_chunk = false

        if !isa(df_chunk_vat, Symbol)

            # update column indexing to start at
            nms_extract = [x for x in names(df_chunk_vat) if !(x in [string(geodata.key_geo)])]
            i_avf = length(nms_extract) + 1

            array_vat_fill[:, 1:(i_avf - 1)] .= df_chunk_vat[:, nms_extract]
            vec_pids_in_vat_chunk_out[1:(i_avf - 1)] .= nms_extract

            # keep geo ids only
            df_chunk_vat = df_chunk_vat[:, [geodata.key_geo]]
        # else
        #    init_df_chunk = (df_chunk_vat == FLAG_CHUNK_NEW)
        end

        n_fill_adj = isa(df_chunk_vat, Symbol) ? 0 : size(df_chunk_vat)[2] - 1
        n_fill = chunk_size_vat_default - n_fill_adj

        @info "Starting with VAT Chunk at table $(nm_chunk)"
    end


    ##  ITERATE

    # intialize some iterator inputs -- 
    dict_c_inputs = format_sparse_adjmat_for_c(graph, nothing)
    arr_vertex_inds_by_edge, dict_vert_to_vert_ind, dict_vert_ind_to_vert = get_vertex_indices(
        dict_c_inputs[:adj],
        graph.vertices[:, graph.field_vertex_id]
    )

    #
    # initialize SharedArray outside of iterator and re-use to avoid cumulative increases in RAM usage
    #   see https://discourse.julialang.org/t/high-ram-usage/67091
    #
    array_shared = SharedArray(range(0, graph.dims[1] - 1) .* Int64.(ones((graph.dims[1], n_repetitions_leiden))))

    for i in enumerate(df_iterate[:, field_design_key])

        # first, check if chunk needs to be initialized
        if init_df_chunk & isa(df_vat, DataFrame)
            
            build_chunk_vat_and_write!(
                array_vat_fill,
                chunk_ind,
                min(i_avf, n_fill),
                get(dict_dbs, db_key_vat, nothing),
                dict_pid_to_chunk,
                df_chunk_vat,
                nm_chunk,
                vec_pids_in_vat_chunk_out,
            )   
            
            # update tracking 
            fill!(array_vat_fill, "")                           # clear the contents after writing
            fill!(vec_pids_in_vat_chunk_out, "")                # same with names
            chunk_ind += 1                                      # update chunk
            df_chunk_vat = copy(df_vat[:, [geodata.key_geo]])   # set to 
            i_avf = 1
            init_df_chunk = false
            n_fill = chunk_size_vat_default                     # fill up to n - 1; the first one comes from the new df_vat
            nm_chunk = get_vat_chunk_name(chunk_ind)            # update the chunk name
        end

        # get primary id and add to tracking
        i, p_id = i
        p_id = Int64(p_id)
        p_id_string = string(p_id)


        ##  VERIFY THAT THE PRIMARY ID HAS NOT ALREADY BEEN CALCULATED

        if (p_id_string in keys(dict_pid_to_chunk))
            @info "$(field_design_key) already in design. Skipping iteration..." 
            continue
        end
        vec_pids_in_vat_chunk_out[i_avf] = p_id_string



        # iteration time information
        t_start_cur = time()
        t_mark = round(t_start_cur - t_start_iteration; digits = 2)
        @info("Starting design key $(p_id):\n\tMark:\t$(t_mark) seconds")

        # get weights for similarity field groups, then get edge weights
        dict_group_weights = Dict(zip(groups, Array(df_iterate[i, fields_design_group_weights])))
        weights_cur = get_weights(
            graph,
            df_similarity,
            similarity_function,
            similarity_fields,
            [geodata.key_geo],
            dict_group_weights;
            log_norm = log_norm,
        )

        # get runtime parameters and call Leiden algorithm
        beta = Float64(df_iterate[i, get(dict_fields_params, :beta, :beta)])
        gamma = Float64(df_iterate[i, get(dict_fields_params, :gamma, :gamma)])

        # init vector
        mem = nothing
        try
            if n_repetitions_leiden > 1
                mem = igraph_leiden_multi_parallel(
                    graph,
                    gamma,
                    beta,
                    igraph_c_lib;
                    alpha = alpha,
                    array_shared = array_shared,
                    n_repetitions = n_repetitions_leiden,
                    tuple_vert_ind_info = (arr_vertex_inds_by_edge, dict_vert_ind_to_vert),
                    vec_weights = weights_cur
                )

            else
                mem = igraph_leiden(
                    graph,
                    gamma,
                    beta,
                    igraph_c_lib;
                    vec_weights = weights_cur
                )
            end

        catch e
            @error "Unable to complete $(field_design_key) = $(p_id): $(e).\nContinuing..."
            continue
        end


        # build the VAT, then setup output--it is always sorted, so should be OK
        df_vat = build_vertex_assignment_table(
            graph,
            mem,
            geodata,
            df_geo_level_crosswalk,
            district_id_prepend;
            field_district = FIELD_DISTRICT,
            n_digits_display_district = n_digits_display_district,
            sort_by_key_geo = true,             # needed for array use, so that everything is in correct order
        )

        # generate metrics
        df_metrics = get_target_overlay_metrics(
            df_vat,
            df_similarity,
            df_overlay,
            df_tessellation_areas,
            geodata,
            field_target_key,
            fields_population;
            metrics_return = metrics_return
        )

        # add keys
        dict_keys = Dict{Symbol, Any}(field_design_key => p_id)
        assign_index_fields!(df_metrics, dict_keys)
        assign_index_fields!(df_vat, dict_keys)

        # update outputs - metrics
        write_iterative_output!(
            df_metrics,
            rt_metric,
            fp_metric,
            i,
            n_iter;
            db_pass = get(dict_dbs, db_key_metric, nothing),
            dict_pass = dict_out,
            dict_pass_headers = dict_out_headers,
            key_dict_pass = :Metric,
        )


        ##  VAT CHUNK UPDATES

        !isa(df_chunk_vat, DataFrame) && (df_chunk_vat = copy(df_vat[:, [geodata.key_geo]]));
        array_vat_fill[:, i_avf] = df_vat[:, FIELD_DISTRICT]
        i_avf += 1

        # initialize the chunk on the next iteration?
        (i_avf > n_fill) && (init_df_chunk = true)


        @info("Design key $(p_id) complete.")
        flush(stdout)
    end


    ##  IF THE ARRAY ISN'T EMPTY, WE NEED TO BUILD AND WRITE BEFORE ENDING

    if (array_vat_fill[1, 1] != "") & isa(df_chunk_vat, DataFrame)
        build_chunk_vat_and_write!(
            array_vat_fill,
            chunk_ind,
            min(i_avf - 1, n_fill),
            get(dict_dbs, db_key_vat, nothing),
            dict_pid_to_chunk,
            df_chunk_vat,
            nm_chunk,
            vec_pids_in_vat_chunk_out,
        )   
    end



    for key in keys(dict_dbs)
        SQLite.DBInterface.close!(dict_dbs[key])
    end

    # concatenate and/or drop nothings
    for key in keys(dict_out)
        modify_iterative_df_dictionary!(key, dict_out, nothing, n_iter + 1, n_iter)
    end

    return dict_out
end


"""Build the VAT Chunk DF and write it. Updates dict_pid_to_chunk in place
"""
function build_chunk_vat_and_write!(
    array_vat_fill::Union{Array, Nothing},
    chunk_id::Union{Int64, Nothing},
    col_max::Union{Int64, Nothing},
    connection::Union{SQLite.DB, Nothing},
    dict_pid_to_chunk::Union{Dict, Nothing},
    df_chunk_vat::Union{DataFrame, Nothing},
    table_name::Union{String, Nothing},
    vec_pids_in_vat_chunk_out::Union{Vector, Nothing},
)   
    # skip if not dataframe is defined
    isa(df_chunk_vat, Nothing) && return 1
    
    ##  BUILD WRITE DF AND UPDATE DICT

    # write df
    df_write = DataFrame(
        array_vat_fill[:, 1:col_max],
        vec_pids_in_vat_chunk_out[1:col_max]
    )

    df_write = hcat(df_chunk_vat, df_write)

    # update dict_pid_to_chunk map
    merge!(
        dict_pid_to_chunk,
        Dict{String, Int64}(
            (x, chunk_id)
            for x in vec_pids_in_vat_chunk_out[1:col_max]
        )
    )

    # check if table name is in;
    SQLite.drop!(connection, table_name; ifexists = true, )
    SQLite.load!(df_write, connection, table_name, )

    return 0
end


"""
# Information


##  Summary

Summarize EOM/UOM for community/district overlays

##  Constructs

```
summarize_cd_overlays(
    df_vat_comm::DataFrame,
    df_vat_district::DataFrame,
    df_vertex_measures::DataFrame,
    graph::SFGraph,
    geo_dataset::CensusStateGeoDataset,
    field_comm::Symbol,
    field_district::Symbol;
    measures::Union{Vector{Symbol}, Nothing} = nothing,
    suffix_comms::Symbol = :COMM,
    suffix_districts::Symbol = :DISTRICT,
)
```


# Arguments and Returns

##  Function Arguments

`df_vat_comms` : DataFrame
    DataFrame, long by vertex in the base tessellation (e.g., blocks), used to assign 
    vertices to communities
`df_vat_districts` : DataFrame
    DataFrame, long by vertex in the base tessellation (e.g., blocks), used to assign 
    vertices to districts
`df_vertex_measures` : DataFrame
    DataFrame, long by vertex in the base tessellation (e.g., blocks), mapping each
    vertex to an associated measure value
`graph` : SFGraph
    SFGraph storing information on vertices
`geo_dataset` : CensusStateGeoDataset
    CensusStateGeoDataset storing fields and other information. Uses key for merging.
`field_comm`: Symbol
    Field in `df_vat_comms` storing the community assignment to evaluate
`field_district`: Symbol
    Field in `df_vat_districts` storing the district assignment to evaluate


##  Keyword Arguments

`measures` : Union{Vector{Symbol}, Nothing}
    Measures to calcuate ESI and UOM for
`suffix_comms` : Symbol
    Suffix for output fields associated with communities
`suffix_districts` : Symbol
    Suffix for output fields associated with districts
"""
function summarize_cd_overlays(
    df_vat_comm::DataFrame,
    df_vat_district::DataFrame,
    df_vertex_measures::DataFrame,
    graph::SFGraph,
    geo_dataset::CensusStateGeoDataset,
    field_comm::Symbol,
    field_district::Symbol;
    measures::Union{Vector{Symbol}, Nothing} = nothing,
    suffix_comms::Symbol = :COMM,
    suffix_districts::Symbol = :DISTRICT,
)
    
    ##  GET MEASURES AND METRICS BASED ON THEM

    measures = get_measures(
        df_vertex_measures,
        geo_dataset,
        measures,
    )
    
    df_metrics = get_comm_district_overlay_metrics(
        df_vat_comm,
        df_vat_district,
        df_vertex_measures,
        graph,
        geo_dataset,
        field_comm,
        field_district;
        measures = measures,
        suffix_comms = suffix_comms,
        suffix_districts = suffix_districts,
    );


    # 
    dict_out = Dict()
    
    for metric in [:ESI, :UOM]
        for measure in measures
            field_weight = Symbol("$(measure)_$(suffix_comms)")
            field = Symbol("$(metric)_$(field_weight)")
    
            value = summarize_district_over_comms_mean(
                df_metrics,
                field,
                field_weight = field_weight,
            )
    
            dict_out[field] = value
        end
    end

    return dict_out
end



function summarize_district_over_comms_mean(
    df_metrics::DataFrame,
    field::Symbol;
    field_weight::Union{Symbol, Nothing} = nothing,
)

    # filter out NAs
    df_filt = filter(
        x -> (x[field] !== NaN),
        df_metrics,
    )

    # get weights
    n = size(df_filt)[1]
    weights = isa(field_weight, Symbol) ? df_filt[:, field_weight] : ones(n)
    weights = Float64.(weights)
    weights ./= sum(weights)

    # calculate weighted mean
    out = df_filt[:, field]' * weights
    
    return out

end



"""
Support function for iterate_design()
"""
function write_iterative_output!(
    df_write::DataFrame,
    return_type::Union{Nothing, Symbol},
    fp_write::Union{Nothing, String},
    iter::Int64,
    n_iter::Int64;
    db_pass::Union{Nothing, SQLite.DB} = nothing,
    dict_pass::Union{Nothing, Dict} = nothing,
    dict_pass_headers::Union{Nothing, Dict} = nothing,
    key_dict_pass::Union{Nothing, Symbol} = nothing
)
    if !isa(return_type, Nothing)
        if return_type == :DataFrame
            modify_iterative_df_dictionary!(
                key_dict_pass,
                dict_pass,
                df_write,
                iter,
                n_iter
            )
        elseif return_type == :CSV
            dict_pass_headers[key_dict_pass] = write_csv_iterative!(
                df_write,
                fp_write;
                header = get(dict_pass_headers, key_dict_pass, nothing)
            )
        elseif return_type == :SQLite
            sql_create_or_append_table_from_df!(
                db_pass,
                df_write,
                uppercase(string(key_dict_pass))
            )
        end
    end
end

# end the module
#end
