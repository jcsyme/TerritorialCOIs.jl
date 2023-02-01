### !! IMPORTANT!! NEED THIS LINE TO FIND CUSTOM MODULES
push!(LOAD_PATH, pwd())

# for jupyter only
#ENV["COLUMNS"] = 240

using Distributed
using SharedArrays
using CSV
using DataFrames
using Dates
using GeoInterface
using Graphs
using LinearAlgebra
using Random
using Shapefile
using SparseArrays
using SQLite
using Statistics


# load analytical staging, including support funictions and census geometry functions
include("setup_analysis.jl")
using CensusGeoFunctions
using GetCensusCOIs
using DataStructures
using ExploratoryCommunities
using iGraphCInterfaces
using iGraphCInterfacesParallel
using InferAdjacencies
using SimilarityFunctions
using SimilarityFieldObjects
using SQLFunctions
using SupportFunctions
using Logging

logger = SimpleLogger(open("log_jl.txt", "w+"))
global_logger(logger)


# some other checks
const similarity_function = SimilarityFunction(config.get("similarity_function"));
const coi_generation_id = "coi_generation_$(now())"
using Serialization




# read in fields for similarity + group ids for weighing similarity scores
df_similarity_fields = read_csv(fp_csv_similarity_fields, true)
df_attribute_similarity_fields_group_id = read_csv(joinpath(dir_ref, "attribute_similarity_fields_group_id.csv"), true)
const sim_fields = SimilarityFields(df_similarity_fields, df_attribute_similarity_fields_group_id)
df_attribute_similarity_fields_group_id = nothing
df_similarity_fields = nothing

# get adjacency
const df_adjmat = retrieve_adjacency_matrix(geo_dataset, dir_geo_adjmats, dir_geo_shp);
##  building graph + similarity data
const graph, dict_simfield_to_level, dict_simfield_to_source, df_similarity = build_all_graph_data(
    geo_dataset,
    df_adjmat,
    Dict(:pl94 => dir_pl, :acs5 => dir_acs),
    sim_fields
);

@time dict_group_to_fields, dict_field_to_group = get_weights_groups(df_similarity, sim_fields, [geo_dataset.key_geo])

const weights_base = get_weights(
    graph,
    df_similarity,
    similarity_function,
    sim_fields,
    [geo_dataset.key_geo]
);

field_key_target = Symbol(config.get(:key_calibration_targets))
fp_targets = check_path(config.get(:fp_calibration_targets), false)
#=
const df_overlay, df_tessellation_areas = call_block_target_overlay_fractions(
    geo_dataset,
    dir_py,
    dir_geo_shp,
    joinpath(dir_out, "tmp.csv"),
    fp_targets,
    field_key_target;
    read_existing_output = true
);

if false
    df_design = build_experimental_design(
        sim_fields,
        1000,
        Dict{Symbol, Tuple}(
            :beta => (0.005, 0.01, 0.015), # (0.005, 0.01, 0.02)
            :gamma => (0.000001, 0.0001, 0.001) # (0.000001, 0.0005, 0.0001)
        ),
        [0.0, 0.5]; # [0.0, 0.25, 0.5, 0.75]
    );
else
    db = SQLite.DB(fp_sql_calibration_database)
    df_design = sql_get_table(db, "DESIGN")
end
=#
# initialize the geo-crosswalk
const df_geo_cw = geo_dataset.get_geo_crosswalk(dir_pl);
