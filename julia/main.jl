# this package is used to to build the adjacency matrix from a shapefile
include("infer_adjacency.jl")


##  retrieve_adjacency_matrix checks for an adjacency matrix, and if it is not present, infers it. If necessary, it will download data from the census
function retrieve_adjacency_matrix(geodata::CensusStateGeoDataset, attribute_gl::AttributeTable, dir_adjmats::String, dir_shp::String)

    # check some paths
    dir_adjmats = check_path(dir_adjmats, false)
    dir_shp = check_path(dir_shp, false)
    fp_csv_adjmat_out = read_adjmat(dir_adjmats, geodata, attribute_gl, "FilePath")

    if !ispath(fp_csv_adjmat_out)

        t0_adjmat = time()

        # check for state data; download if necessary
        dir_shape_level = geodata.get_state_data!(:tiger_line, dir_shp)#get_state_geodata!(geodata, dir_shp, false, true)
        fp_shp_to_generate_adjacency = joinpath(dir_shape_level, basename(dir_shape_level)*".shp")

        # if block-level needs to be inferred, first infer block-group level
        if geo_dataset.geo_level == "block"

            @info "\nAdjacency at block level is to be inferred. To save time, we will first determine adjacency at the block group level.\n"

            # create block group dataset object
            geo_dataset_bg = CensusStateGeoDataset(
                geo_dataset.state_abv,
                geo_dataset.census_year,
                "block_group",
                geo_dataset.df_census_reference
            )

            @info "\nChecking availability of block group dataset... "
            # check for availability of bg dataset
            fp_csv_adjmat_bg = joinpath(dir_adjmats, geo_dataset_bg.filename_adjmat)
            if !ispath(fp_csv_adjmat_bg)

                # download state bg data and infer the adjacency matrix, then write

                @info "block group dataset '$(fp_csv_adjmat_bg)' not found.\nInferring..."
                dir_shape_level_bg = geo_dataset_bg.get_state_data!(:tiger_line, dir_shp)#get_state_geodata!(geo_dataset_bg, dir_shp, false, true)
                # START HERE AGAIN
                fp_shp_to_generate_bg_adjacency = joinpath(dir_shape_level_bg, basename(dir_shape_level_bg)*".shp")
                df_adjmat_bg = infer_adjacency_matrix(fp_shp_to_generate_bg_adjacency, geo_dataset_bg.key_geo_by_year, geo_dataset_bg.key_geo, 1000)
                @info "Done.\nWriting to file..."
                CSV.write(fp_csv_adjmat_bg, df_adjmat_bg)
                @info "Done.\n"
            else

                # read existing adjacency matrix

                @info ("block group dataset '$(fp_csv_adjmat_bg)' found. Reading from file...")
                df_adjmat_bg = read_adjmat(dir_adjmats, geo_dataset_bg, attribute_gl)
                @info "Done.\n"
            end

            @info "\nInitializing shape table and map of row index to block groups..."
            # read shapefile block table to map block row index (for adj) to cbg
            table_shp_block = Shapefile.Table(fp_shp_to_generate_adjacency)
            strlen_bg = attribute_gl.field_maps["geo_level_to_fips_code_length"]["block_group"]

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
        df_adjmat = read_adjmat(dir_adjmats, geodata, attribute_gl)
    end

    return df_adjmat
end

##  function for getting pl94 data
function get_pl_data(
    geodata::CensusStateGeoDataset,
    attribute_gl::AttributeTable,
    mode::String,
    dir_csv::String,
    query::String
)

    # get the string length for cleaning the fips code
    strlen = attribute_gl.field_maps["geo_level_to_fips_code_length"][geodata.geo_level]

    if mode == "csv"
        # check directory for pl csv
        dir_csv = check_path(dir_csv, false)
        fp_csv = check_path(joinpath(dir_csv, "pl94_extraction_fields_$(geodata.geo_level).csv"), false)
    elseif mode == "sql"
        print("SQL retrieval currently undefined")
    else
        error("Invalid mode '$(mode)': 'csv' and 'sql' are valid.")
    end

    # read output, clean fips, and reduce to state
    df_pl_data_ext = get_table(mode, fp_csv, query)
    df_pl_data_ext[!, geodata.key_geo] = clean_geo_id.(df_pl_data_ext[!, geodata.key_geo], strlen)
    df_pl_data_ext[!, :state] = fips_component_from_fips(df_pl_data_ext[:, geodata.key_geo], "state", attribute_gl)
    filter!(x -> (x[:state] == geodata.state_fips), df_pl_data_ext)
    select!(df_pl_data_ext, Not(:state))

    if nrow(df_pl_data_ext) == 0
        #
        # temp: can add ability to extract it here
        #
        error("No PL-94 state data found for state '$(geodata.state_name)'. ")
    end

    return df_pl_data_ext
end

##  final function to generate data necessary to pass to igraph_leiden
"""
    build_all_graph_data(
        geodata::CensusStateGeoDataset,
        attribute_gl::AttributeTable,
        df_adjacency::DataFrame,
        dict_data_info::Dict{Symbol, Dict{Symbol, Any}}
    )

    Construct the graph data required for clustering

    - geodata: CensusStateGeoDataset representing the state, census year, and associated information

    - attribute_gl: AttributeTable for GeoLevels

    - df_adjacency: an unweighted sparse adjacency matrix with fields (geodata.key_geo)_i and (geodata.key_geo)_j

    - dict_data_info: dictionary used to define datasets for edge weighting. Keys are Census datasets (e.g., pl94, acs5) and values are dictionaies.

        - Each sub dictionary includes the keys :path and :extraction_fields

        - dict_data_info has structure:

        dict_data_info = Dict(
            :dataset_1 => Dict(
                :path => "/PATH_TO_DATADIR",
                :extraction_fields => [:field_1, ... , :field_n]
            ),
            ...
        )
"""
function build_all_graph_data(
    geodata::CensusStateGeoDataset,
    attribute_gl::AttributeTable,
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
    strlen = attribute_gl.field_maps["geo_level_to_fips_code_length"][geodata.geo_level]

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
    dict_graph = prepare_sparse_adjmat(df_adjacency, field_key_i, field_key_j, :weight);

    # using the graph data, initialize
    df_sim = copy(dict_graph[dict_graph_vertex_key])
    df_sim[!, geodata.key_geo] = clean_geo_id.(df_sim[:, :vertex_name], strlen)
    select!(df_sim, Not(:vertex_name))

    ##  get component data sets
    dict_simfield_level, dict_simfield_source, df_sim = geodata.build_grouped_census_data(
        dict_dirs,
        similarity_fields,
        attribute_gl
    )

    # add vetex id and check if additional dataframes need to be merged in
    df_sim = leftjoin(df_sim, dict_graph[dict_graph_vertex_key], on = geo_dataset.key_geo => :vertex_name)
    df_sim = merge_multi_dfs([df_sim; dfs_to_merge], [geo_dataset.key_geo])

    return dict_graph, dict_simfield_level, dict_simfield_source, df_sim
end
