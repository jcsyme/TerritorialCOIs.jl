################################
#    SHINY ShinyVisualizations #
################################
#=
module ShinyVisualizations

# load required modules
using DataFrames
using Dates
using CSV
# local modules
using CensusGeoFunctions
using COIDataStructures
using SupportFunctions
using ShapefileOperations

# export functions and structures
export build_community_aggregate_population_data
export build_tool_attribute_cs
export build_tool_attribute_edgexw
export build_tool_attribute_node
export build_tool_attribute_population
export build_tool_attribute_sample
export format_session_key_as_directory
export generate_session_key
export ShinyVizualizationData1
=#

##########################
###                    ###
###    BUILD MODULE    ###
###                    ###
##########################

##  set the session key, used in files
session_key = "coi_generation_id"

##  aggregate population data
function build_community_aggregate_population_data(
    df_population_data::DataFrame,
    df_group_index::Union{DataFrame, Nothing},
    fields_dat::Array{Symbol, 1},
    fields_groupby::Array{Symbol, 1};
    agg_func::Function = sum
)
    # some checks
    !isa(df_group_index, Nothing) ? check_fields!(df_group_index, fields_groupby) : check_fields!(df_population_data, fields_groupby)
    fields_dat = [x for x in fields_dat if x in Symbol.(names(df_population_data))]

    if !isa(df_group_index, Nothing)
        # merge
        fields_merge = Symbol.(intersect(names(df_population_data), names(df_group_index)))
        df_agg = leftjoin(df_population_data, df_group_index, on = fields_merge)
    else
        df_agg = copy(df_population_data)
    end

    # aggregate fields by summation
    select!(df_agg, [fields_groupby; fields_dat])
    dict_agg = Dict(zip(fields_dat, [agg_func for x in fields_dat]))
    df_agg = combine(groupby(df_agg, fields_groupby), dict_agg...; renamecols = false)

    fields_ord = [fields_groupby; sort(fields_dat)]

    return select(df_agg, fields_ord)
end


##  build a community scenario id table that will work
"""
    build_tool_attribute_cs(
        df_samples::DataFrame,
        similarity_fields::SimilarityFields;
        algorithm::String = "leiden",
        level::Int64 = 0,
        field_algorithm::Symbol = :algorithm,
        field_description::Symbol = :description,
        field_include::Symbol = :include,
        field_key_community_scenarios = :cs_id,
        field_key_samples::Symbol = :sample_id,
        field_level = :level,
        regex_sim_fields_group::Regex = r"similarity_fields_group_id_(.+)"
    )

    CONTINUED...
"""
function build_tool_attribute_cs(
    df_samples::DataFrame,
    similarity_fields::SimilarityFields;
    algorithm::String = "leiden",
    level::Int64 = 0,
    field_algorithm::Symbol = :algorithm,
    field_description::Symbol = :description,
    field_include::Symbol = :include,
    field_key_community_scenarios = :cs_id,
    field_key_samples::Symbol = :sample_id,
    field_level = :level,
    regex_sim_fields_group::Regex = r"similarity_fields_group_id_(.+)"
)
    # get a field map
    dict_similarity_group_id_to_desc = similarity_fields.attribute_similarity_fields_group_id.field_maps["similarity_fields_group_id_to_description"]

    # get similarity group fields
    vec_matches = match.((regex_sim_fields_group, ), names(df_samples))
    fields_matches = [string(x.match) for x in vec_matches if !isa(x, Nothing)]
    dict_group_to_field = Dict([(tryparse(Int64, string(x.captures[1])), x.match) for x in vec_matches if !isa(x, Nothing)])
    dict_field_to_group = build_dict_inverse(dict_group_to_field)
    groups_ordered_by_sampl_fields = get.((dict_field_to_group, ), fields_matches, nothing)

    # initialize new column, then iterate to build descriptions
    new_col_desc = ["" for x in 1:nrow(df_samples)]

    for i in 1:nrow(df_samples)

        row = df_samples[i, :]
        vec_desc = []

        for field in fields_matches
            if (row[field] == 1)
                group_id = get(dict_field_to_group, field, nothing)
                desc_cur = !isa(group_id, Nothing) ? get(dict_similarity_group_id_to_desc, group_id, nothing) : nothing
                !isa(desc_cur, Nothing) ? push!(vec_desc, desc_cur) : nothing
            end
        end

        desc = (length(vec_desc) == length(fields_matches)) ? "All Demographic" : join(vec_desc, ", ", ", and ")
        new_col_desc[i] = desc
    end

    # build output dataframe
    df_out = copy(df_samples[:, [field_key_samples]])
    df_out[!, field_key_community_scenarios] = df_out[:, field_key_samples]
    df_out[!, field_algorithm] .= algorithm
    df_out[!, field_description] = new_col_desc
    df_out[!, field_include] .= 1
    df_out[!, field_level] .= level

    # order
    fields_ord = [field_key_community_scenarios, field_algorithm, field_level, field_key_samples, field_description, field_include]
    select!(df_out, fields_ord)

    return df_out
end


##  format edges for tool export
function build_tool_attribute_edge(
    df_edge_weights::DataFrame,
    geodata::CensusStateGeoDataset,
    dict_graph_info::Dict{String, DataFrame};
    field_geo_key::Union{Symbol, Nothing} = nothing
)
    # some checks
    check_keys!(dict_graph_info, ["vertex_id"])
    check_fields!(dict_graph_info["vertex_id"], [:vertex_id, :vertex_name])
    field_geo_key = isa(field_geo_key, Nothing) ? geodata.key_geo : field_geo_key
    # Symbol(lowercase("$(geodata.key_geo)$(geodata.census_year - 2000)"))

    # some field control
    ("weight" in names(df_edge_weights)) ? select!(df_edge_weights, Not([:weight])) : nothing
    dict_rnm = Dict([(Symbol(x), Symbol(replace(x, "weight" => "gamma"))) for x in names(df_edge_weights) if occursin("weight", x)])
    merge!(dict_rnm, Dict([(Symbol(x), Symbol(replace(x, "vertex" => "node_id"))) for x in names(df_ews) if occursin("vertex", x)]))
    df_edge = rename(df_ews, dict_rnm)

    # merge in info - i/j
    fields_node_side = []
    for side in [:i, :j]
        field_node_side = Symbol("node_id_$(side)")
        df_edge = leftjoin(df_edge, dict_graph_info["vertex_id"][:, [:vertex_id, :vertex_name]], on = field_node_side => :vertex_id)
        field_geo_key_side = Symbol("$(field_geo_key)_$(side)")
        rename!(df_edge, Dict(:vertex_name => field_geo_key_side))

        push!(fields_node_side, field_node_side)
        push!(fields_node_side, field_geo_key_side)
    end

    # order
    fields_ord = [[:edge_id]; sort(fields_node_side); [Symbol(x) for x in names(df_edge) if occursin("gamma", x)]]
    select!(df_edge, fields_ord)

    return df_edge
end


##  format nodes for tool export
function build_tool_attribute_node(
    df_block_group_assignment::DataFrame,
    geodata::CensusStateGeoDataset,
    dir_shp::String;
    field_geo_key::Union{Symbol, Nothing} = nothing
)

    dir_shp = check_path(dir_shp, false)

    # initialize some info
    field_geo_key = isa(field_geo_key, Nothing) ? geodata.key_geo : field_geo_key
    #  Symbol(lowercase("$(geodata.key_geo)$(geodata.census_year - 2000)"))
    dict_rnm = Dict(:vertex_id => :node_id, :vertex_name => field_geo_key)

    # some component dataframes
    df_centroids = geodata.get_tl_centroids(dir_shp)

    # build output dataframe
    df_node = rename(df_block_group_assignment, dict_rnm)
    df_node = leftjoin(df_node, df_centroids, on = field_geo_key => geodata.key_geo)

    return df_node
end


##  population table, giving populations, proportions by population, and percentiles by community
function build_tool_attribute_population(
    df_population_data::DataFrame,
    df_attribute_node::DataFrame,
    df_community_scenario::DataFrame,
    geodata::CensusStateGeoDataset,
    similarity_fields::SimilarityFields;
    field_comm_id::Symbol= :comm_id,
    field_cs_id::Symbol = :cs_id,
    field_key_geo::Union{Symbol, Nothing} = nothing,
    field_template_prepend_comm_prop::String = "community_proportions",
    field_template_prepend_intra_cs_percentile::String = "intra_cs_percentile",
    field_template_prepend_pop::String = "population"
)
    # initializations
    field_key_geo = isa(field_key_geo, Nothing) ? geodata.key_geo : field_key_geo
    check_fields!(df_population_data, [field_key_geo])
    check_fields!(df_attribute_node, [field_key_geo])

    # data fields included
    fields_dat = Symbol.(sort(collect(Set(sim_fields.table_similarity_fields[:, :field_agg]))))
    fields_pops = Symbol.(("$(field_template_prepend_pop)-").*string.(fields_dat))
    fields_percs = Symbol.(("$(field_template_prepend_intra_cs_percentile)-").*string.(fields_dat))
    fields_props = Symbol.(("$(field_template_prepend_comm_prop)-").*string.(fields_dat))

    ##  GET AGGREGATE POPULATIONS

    init_df_q = true
    cs_ids = df_community_scenario[:, field_cs_id]
    for id in enumerate(cs_ids)
        i, id = id

        fields_groupby = [Symbol("$(field_comm_id)_$(id)")]

        # get the aggregated data frame
        df_agg = build_community_aggregate_population_data(
            df_population_data[:, [[field_key_geo]; fields_dat]],
            df_attribute_node[:, [[field_key_geo]; fields_groupby]],
            fields_dat,
            fields_groupby
        );

        # add some key fields
        rename!(df_agg, Dict(fields_groupby[1] => Symbol(field_comm_id)))
        df_agg[!, field_cs_id] .= id

        # add percentiles
        mat_percs = get_crude_percentiles(Matrix(df_agg[:, fields_dat]); axis = 1)
        mat_percs = DataFrame(mat_percs, Symbol.(fields_percs))
        df_agg = hcat(df_agg, mat_percs)

        # build the output data frame
        if init_df_q
            df_out = [df_agg for x in cs_ids]
            init_df_q = false
        else
            df_out[i] = select(df_agg, Symbol.(names(df_out[1])))
        end
    end

    df_out = vcat(df_out...)


    ##  ADD PROPORTIONS

    if !isa(similarity_fields.field_pop_total, Nothing)
        proceed_q = check_fields!(df_out, [similarity_fields.field_pop_total]; throw_error_q = true)
        mat_props = coalesce(Matrix(df_out[:, fields_dat]) ./ df_out[:, similarity_fields.field_pop_total], 0.0)
        mat_props = DataFrame(mat_props, Symbol.(fields_props))

        df_out = hcat(df_out, mat_props)
    else
        @error("No total population field was found in the node attribute data frame. Check the source table for similarity fields and ensure that there is a field spcified as $(similarity_fields.field_pop_total_flag)")
    end

    df_out = filter(x -> (x[field_comm_id] !== missing), df_out)
    rename!(df_out, Dict(zip(fields_dat, fields_pops)))
    select!(df_out, [[field_comm_id, field_cs_id]; sort(fields_pops); sort(fields_props); sort(fields_percs)])

    return df_out

end


##  build the basic sample id table
function build_tool_attribute_sample(
    df_samples::DataFrame;
    field_key::Symbol = :primary_id,
    field_key_sample::Symbol = :sample_id
)
    # some checks
    check_fields!(df_samples, [field_key])
    df_samples_out = copy(df_samples)

    # clean the table
    rename!(df_samples_out, field_key => field_key_sample)
    fields_ord = [Symbol(x) for x in names(df_samples_out) if !(Symbol(x) in [field_key_sample])]

    return df_samples_out[:, [[field_key_sample]; fields_ord]]
end


##  convert the coi generation id to a valid directory
function format_session_key_as_directory(skey::String)

    # replacement rules
    dict_repl = Dict{String, String}(":" => "_", "." => "_")

    dirname_out = str_replace(skey, dict_repl)
    dirname_out = "DATA_$(dirname_out)"

    return dirname_out
end


##  generate a COI generation id to use
function generate_session_key(key::String = session_key)
    prepend = replace(key, "_id" => "")
    return  "$(prepend)_$(now())"
end

##
struct ShinyVizualizationData1

    dir_tool::String
    geodata::CensusStateGeoDataset
    dir_tool_ref::String
    dir_tool_ref_state::String
    dir_tool_ref_state_cgid::String
    dir_tool_ref_state_cgid_shp::String
    dir_tool_ref_state_shp::String

    function ShinyVizualizationData1(dir_tool::String)

        # check the path of the tool and reference data (errors if they are not found)
        dir_tool = check_path(dir_tool, false; throw_error_q = true)
        dir_tool_ref = check_path(joinpath(dir_tool, "ref"), false; throw_error_q = true)

        # setup directory structure for creatable paths
        dir_tool_ref_state = check_path(joinpath(dir_tool_ref, geo_dataset.state_abv), true)
        dir_tool_ref_state_cgid = check_path(joinpath(dir_tool_ref_state, format_session_key_as_directory(coi_generation_id)), true)
        dir_tool_ref_state_shp = check_path(joinpath(dir_tool_ref_state, "shp"), true)
        dir_tool_ref_state_cgid_shp = check_path(joinpath(dir_tool_ref_state_cgid, "shp"), true)


        ###################################
        #     FUNCTION SPECIFICATIONS     #
        ###################################


        return new(
            dir_tool,
            dir_tool_ref,
            dir_tool_ref_state,
            dir_tool_ref_state_cgid,
            dir_tool_ref_state_cgid_shp,
            dir_tool_ref_state_shp
        )
    end

end

# end
