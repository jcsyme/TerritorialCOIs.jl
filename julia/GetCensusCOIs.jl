# this package is used to to build the adjacency matrix from a shapefile


#module GetCensusCOIs

#=
# load required modules
using CSV
using DataFrames
using Shapefile


# local modules
using CensusGeoFunctions
using COIDataStructures
using InferAdjacencies
using SimilarityFieldObjects
using SupportFunctions

# export functions and structures
export build_all_graph_data
export prepare_sparse_adjmat
export read_adjmat
export retrieve_adjacency_matrix
=#


##########################
###                    ###
###    BUILD MODULE    ###
###                    ###
##########################


"""
Prepares the sparse adjacency matrix by creating a vertex id and map to vertex names, inferred from edge list. Returns a Graph structure.

# Constructs

```
prepare_sparse_adjmat(
    sparse_adjmat::DataFrame,
    field_i::Symbol,
    field_j::Symbol,
    field_w::Symbol
)
```


# Function Arguments

- `sparse_adjmat`: DataFrame with basic undirected graph
- `field_i`: field in `sparse_adjmat` containing vertex i for each edge
- `field_j`: field in `sparse_adjmat` containing vertex j for each edge
- `field_w`: field in `sparse_adjmat` containing weights

"""
function prepare_sparse_adjmat(
    sparse_adjmat::DataFrame,
    field_i::Symbol,
    field_j::Symbol,
    field_w::Symbol
)

    # verify fields
    fields_req = [field_i, field_j, field_w]
    check_fields!(sparse_adjmat, fields_req)

    # create ids
    sparse_adjmat = unique(sparse_adjmat)
    vertices = sort(collect(Base.union(Set(sparse_adjmat[:, field_i]), Set(sparse_adjmat[:, field_j]))))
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

    sparse_adjmat[!, :edge_id] = Int64.(0:(nrow(sparse_adjmat) - 1))
    sparse_adjmat[!, :vertex_i] = Int64.(sparse_adjmat[!, :vertex_i])
    sparse_adjmat[!, :vertex_j] = Int64.(sparse_adjmat[!, :vertex_j])
    select!(sparse_adjmat, [:edge_id, :vertex_i, :vertex_j, :weight])

    graph_out = SFGraph(
        df_vid,
        sparse_adjmat;
        field_edge_id = :edge_id,
        field_edge_weight = :weight,
        field_vertex_i = :vertex_i,
        field_vertex_id = :vertex_id,
        field_vertex_j = :vertex_j,
        field_vertex_name = :vertex_name
    )

    return graph_out
end


##  read an adjacency matrix
function read_adjmat(
    dir_adjmats::String,
    census_sgd::CensusStateGeoDataset,
    return_type::String = "DataFrame"
)

    fp_read = joinpath(dir_adjmats, census_sgd.filename_adjmat)

    if return_type == "FilePath"
        return fp_read
    elseif return_type == "DataFrame"

        fp_read = check_path(fp_read, false)

        # read the adjacency matrix, then check fields
        df_adjmat = read_csv(fp_read, true);
        field_i = Symbol("$(census_sgd.key_geo)_i")
        field_j = Symbol("$(census_sgd.key_geo)_j")
        fields_req = [field_i, field_j]
        check_fields!(df_adjmat, fields_req)

        # clean geoids
        strlen_geoid = census_sgd.attribute_table_geo_level.field_maps["geo_level_to_fips_code_length"][census_sgd.geo_level]
        for fld in fields_req
            df_adjmat[!, fld] = clean_geo_id.(df_adjmat[!, fld], strlen_geoid)
        end

        return df_adjmat
    end
end


##  retrieve_adjacency_matrix checks for an adjacency matrix, and if it is not present, infers it. If necessary, it will download data from the census
function retrieve_adjacency_matrix(
    geodata::CensusStateGeoDataset,
    dir_adjmats::String,
    dir_shp::String
)

    # check some paths
    dir_adjmats = check_path(dir_adjmats, false)
    dir_shp = check_path(dir_shp, false)
    fp_csv_adjmat_out = read_adjmat(dir_adjmats, geodata, "FilePath")

    if !ispath(fp_csv_adjmat_out)

        t0_adjmat = time()

        # check for state data; download if necessary
        dir_shape_level = geodata.get_state_data!(:tiger_line, dir_shp)#get_state_geodata!(geodata, dir_shp, false, true)
        fp_shp_to_generate_adjacency = joinpath(dir_shape_level, basename(dir_shape_level)*".shp")

        # if block-level needs to be inferred, first infer block-group level
        if geodata.geo_level == "block"

            @info "\nAdjacency at block level is to be inferred. To save time, we will first determine adjacency at the block group level.\n"

            # create block group dataset object
            geodata_bg = CensusStateGeoDataset(
                geodata.state_abv,
                geodata.census_year,
                "block_group",
                geodata.df_census_reference,
                geodata.attribute_table_geo_level
            )

            @info "\nChecking availability of block group dataset... "
            # check for availability of bg dataset
            fp_csv_adjmat_bg = joinpath(dir_adjmats, geodata_bg.filename_adjmat)
            if !ispath(fp_csv_adjmat_bg)

                # download state bg data and infer the adjacency matrix, then write

                @info "block group dataset '$(fp_csv_adjmat_bg)' not found.\nInferring..."
                dir_shape_level_bg = geodata_bg.get_state_data!(:tiger_line, dir_shp)#get_state_geodata!(geodata_bg, dir_shp, false, true)
                # START HERE AGAIN
                fp_shp_to_generate_bg_adjacency = joinpath(dir_shape_level_bg, basename(dir_shape_level_bg)*".shp")
                df_adjmat_bg = infer_adjacency_matrix(fp_shp_to_generate_bg_adjacency, geodata_bg.key_geo_by_year, geodata_bg.key_geo, 1000)
                @info "Done.\nWriting to file..."
                CSV.write(fp_csv_adjmat_bg, df_adjmat_bg)
                @info "Done.\n"
            else

                # read existing adjacency matrix

                @info ("block group dataset '$(fp_csv_adjmat_bg)' found. Reading from file...")
                df_adjmat_bg = read_adjmat(dir_adjmats, geodata_bg)
                @info "Done.\n"
            end

            @info "\nInitializing shape table and map of row index to block groups..."
            # read shapefile block table to map block row index (for adj) to cbg
            table_shp_block = Shapefile.Table(fp_shp_to_generate_adjacency)
            strlen_bg = geodata.attribute_table_geo_level.field_maps["geo_level_to_fips_code_length"]["block_group"]

            field_key_block = Symbol("$(geodata.key_geo)_BLOCK")
            field_key_block_group = Symbol("$(geodata.key_geo)_BLOCK_GROUP")
            field_key_i = Symbol("$(geodata.key_geo)_i")
            field_key_j = Symbol("$(geodata.key_geo)_j")
            field_shp_index = :SHAPE_IND

            df_prelim = DataFrame(field_key_block => Shapefile.getproperty(table_shp_block, geodata.key_geo_by_year))
            df_prelim[:, :SHAPE_IND] = Int64.(1:nrow(df_prelim))
            df_prelim[!, field_key_block_group] = String.(SubString.(df_prelim[:, field_key_block], 1, strlen_bg));
            @info "Done.\n"

            @info "\nStarting partial adjacency dictionary..."
            # generate the partial adjacency dictionary (CBG GEOID to Set of row indices)
            dict_partialadj = adjmat_to_partial_adjdict_with_subunits(
                df_adjmat_bg,
                df_prelim[:, [field_shp_index, field_key_block_group]],
                field_key_i,
                field_key_j,
                field_shp_index,
                field_key_block_group
            );
            dict_partialadj = Dict{String, Set{Int64}}(dict_partialadj);
            @info "Done.\n\n"

            # infer the adjacency matrix with the dictionary mapping parent units (CBGs) to possible indices. Narrows search space
            df_adjmat = infer_adjacency_matrix(fp_shp_to_generate_adjacency, geodata.key_geo_by_year, geodata.key_geo, 1000, dict_partialadj, df_prelim[!, field_key_block_group])
        else
            df_adjmat = infer_adjacency_matrix(fp_shp_to_generate_adjacency, geodata.key_geo_by_year, geodata.key_geo, 1000)
        end

        @info "\nWriting output to $(fp_csv_adjmat_out)... "
        # store output
        CSV.write(fp_csv_adjmat_out, df_adjmat)
        @info "Done.\n"

        t1_adjmat = time()

        @info "\n\nAdjmat inferrence complete in $(round((t0_adjmat - t1_adjmat)/60; digits = 2)) minutes.\n"

    else
        df_adjmat = read_adjmat(dir_adjmats, geodata)
    end

    return df_adjmat
end


##  final function to generate data necessary to pass to igraph_leiden
"""
Construct the graph data required for clustering

# Constructs

```
build_all_graph_data(
    geodata::CensusStateGeoDataset,
    df_adjacency::DataFrame,
    dict_data_info::Dict{Symbol, Dict{Symbol, Any}}
)
```


# Function Arguments

- geodata: CensusStateGeoDataset representing the state, census year, and associated information
- df_adjacency: an unweighted sparse adjacency matrix with fields (geodata.key_geo)_i and (geodata.key_geo)_j
- dict_data_info: dictionary used to define datasets for edge weighting. Keys are Census datasets (e.g., pl94, acs5) and values are dictionaries.
    * Each sub dictionary includes the keys :path and :extraction_fields
    * dict_data_info has the following structure:
    ```
    dict_data_info = Dict(
        :dataset_1 => Dict(
            :path => "/PATH_TO_DATADIR",
            :extraction_fields => [:field_1, ... , :field_n]
        ),
        :dataset_2 => Dict(
            ...
        )
        ...
    )
    ```
"""
function build_all_graph_data(
    geodata::CensusStateGeoDataset,
    df_adjacency::DataFrame,
    dict_dirs::Dict{Symbol, String},
    similarity_fields::SimilarityFields,
    dfs_to_merge::Array{DataFrame, 1} = Array{DataFrame, 1}();
    dict_graph_vertex_key::String = "vertex_id"
)

    # validation and basic init
    field_key_i = Symbol("$(geodata.key_geo)_i")
    field_key_j = Symbol("$(geodata.key_geo)_j")
    check_fields!(df_adjacency, [field_key_i, field_key_j])
    strlen = geodata.attribute_table_geo_level.field_maps["geo_level_to_fips_code_length"][geodata.geo_level]

    # check the data info dictinoary
    datasets = collect(keys(dict_dirs))
    for k in datasets
        # check keys and then validity of types
        keep_q = ispath(dict_dirs[k])
        !keep_q ? @info("Path $(dict_dirs[k]) not found. It will be removed.") : nothing
        !keep_q ? pop!(dict_dirs, k) : nothing
    end
    # update
    datasets = collect(keys(dict_dirs))
    if length(datasets) == 0
        @error "No valid datasets were entered in build_all_graph_data. Returning nothing."
        return nothing
    end

    # add dummy weight and generate graph dictionary
    df_adjacency[:, :weight] = ones(nrow(df_adjacency))
    graph_out = prepare_sparse_adjmat(df_adjacency, field_key_i, field_key_j, :weight);

    # using the graph data, initialize
    df_sim = copy(graph_out.vertices)
    df_sim[!, geodata.key_geo] = clean_geo_id.(df_sim[:, :vertex_name], strlen)
    select!(df_sim, Not(:vertex_name))

    ##  get component data sets
    dict_simfield_level, dict_simfield_source, df_sim = geodata.build_grouped_census_data(
        dict_dirs,
        similarity_fields
    )

    # add vetex id and check if additional dataframes need to be merged in
    df_sim = leftjoin(df_sim, graph_out.vertices, on = geodata.key_geo => :vertex_name)
    df_sim = merge_multi_dfs([df_sim; dfs_to_merge], [geodata.key_geo])

    return graph_out, dict_simfield_level, dict_simfield_source, df_sim
end

#end
