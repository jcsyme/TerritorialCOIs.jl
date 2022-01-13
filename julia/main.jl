##  retrieve_adjacency_matrix checks for an adjacency matrix, and if it is not present, infers it. If necessary, it will download data from the census
function retrieve_adjacency_matrix(geodata::CensusStateGeoDataset, attribute_gl::AttributeTable, dir_adjmats::String, dir_shp::String)

    # check some paths
    dir_adjmats = check_path(dir_adjmats, false)
    dir_shp = check_path(dir_shp, false)
    fp_csv_adjmat_out = read_adjmat(dir_adjmats, geodata, attribute_gl, "FilePath")

    if !ispath(fp_csv_adjmat_out)

        t0_adjmat = time()
        # get the shape file used to build the adjacency matrix
        include("infer_adjacency.jl")

        # check for state data; download if necessary
        dir_shape_level = get_state_geodata!(geodata, dir_shp, false, true)
        fp_shp_to_generate_adjacency = joinpath(dir_shape_level, basename(dir_shape_level)*".shp")

        # if block-level needs to be inferred, first infer block-group level
        if geo_dataset.geo_level == "block"

            print("\nAdjacency at block level is to be inferred. To save time, we will first determine adjacency at the block group level.\n")

            # create block group dataset object
            geo_dataset_bg = CensusStateGeoDataset(
                geo_dataset.state_abv,
                geo_dataset.census_year,
                "block_group",
                geo_dataset.df_census_reference
            )

            print("\nChecking availability of block group dataset... ")
            # check for availability of bg dataset
            fp_csv_adjmat_bg = joinpath(dir_adjmats, geo_dataset_bg.adjmat_filename)
            if !ispath(fp_csv_adjmat_bg)

                # download state bg data and infer the adjacency matrix, then write

                print("block group dataset '$(fp_csv_adjmat_bg)' not found.\nInferring...")
                dir_shape_level_bg = get_state_geodata!(geo_dataset_bg, dir_shp, false, true)
                # START HERE AGAIN
                fp_shp_to_generate_bg_adjacency = joinpath(dir_shape_level_bg, basename(dir_shape_level_bg)*".shp")
                df_adjmat_bg = infer_adjacency_matrix(fp_shp_to_generate_bg_adjacency, geo_dataset_bg.geo_key_by_year, geo_dataset_bg.geo_key, 1000)
                print("Done.\nWriting to file...")
                CSV.write(fp_csv_adjmat_bg, df_adjmat_bg)
                print("Done.\n")
            else

                # read existing adjacency matrix

                print("block group dataset '$(fp_csv_adjmat_bg)' found. Reading from file...")
                df_adjmat_bg = read_adjmat(dir_adjmats, geo_dataset_bg, attribute_gl)
                print("Done.\n")
            end

            print("\nInitializing shape table and map of row index to block groups...")
            # read shapefile block table to map block row index (for adj) to cbg
            table_shp_block = Shapefile.Table(fp_shp_to_generate_adjacency)
            strlen_bg = attribute_gl.field_maps["geo_level_to_fips_code_length"]["block_group"]

            field_key_block = Symbol("$(geodata.geo_key)_BLOCK")
            field_key_block_group = Symbol("$(geodata.geo_key)_BLOCK_GROUP")
            field_key_i = Symbol("$(geodata.geo_key)_i")
            field_key_j = Symbol("$(geodata.geo_key)_j")
            field_shp_index = :SHAPE_IND

            df_prelim = DataFrame(field_key_block => Shapefile.getproperty(table_shp_block, geodata.geo_key_by_year))
            df_prelim[:, :SHAPE_IND] = Int64.(1:nrow(df_prelim))
            df_prelim[!, field_key_block_group] = String.(SubString.(df_prelim[:, field_key_block], 1, strlen_bg));
            print("Done.\n")

            print("\nStarting partial adjacency dictionary...")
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
            print("Done.\n\n")

            # infer the adjacency matrix with the dictionary mapping parent units (CBGs) to possible indices. Narrows search space
            df_adjmat = infer_adjacency_matrix(fp_shp_to_generate_adjacency, geodata.geo_key_by_year, geodata.geo_key, 1000, dict_partialadj, df_prelim[!, field_key_block_group])
        else
            df_adjmat = infer_adjacency_matrix(fp_shp_to_generate_adjacency, geodata.geo_key_by_year, geodata.geo_key, 1000)
        end

        print("\nWriting output to $(fp_csv_adjmat_out)... ")
        # store output
        CSV.write(fp_csv_adjmat_out, df_adjmat)
        print("Done.\n")

        t1_adjmat = time()

        print("\n\nAdjmat inferrence complete in $(round((t0_adjmat - t1_adjmat)/60; digits = 2)) minutes.\n")

    else
        print("")
        df_adjmat = read_adjmat(dir_adjmats, geodata, attribute_gl)
    end

    return df_adjmat
end

##  function for getting pl94 data
function get_pl_data(geodata::CensusStateGeoDataset, attribute_gl::AttributeTable, mode::String, dir_csv::String, query::String)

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
    df_pl_data_ext[!, geodata.geo_key] = clean_geo_id.(df_pl_data_ext[!, geodata.geo_key], strlen)
    df_pl_data_ext[!, :state] = fips_component_from_fips(df_pl_data_ext[:, geodata.geo_key], "state", attribute_gl)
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
function build_all_graph_data(geodata::CensusStateGeoDataset, attribute_gl::AttributeTable, df_adjacency::DataFrame, dict_dirs::Dict{Symbol, String})

    # validation and basic init
    field_key_i = Symbol("$(geodata.geo_key)_i")
    field_key_j = Symbol("$(geodata.geo_key)_j")
    check_fields!(df_adjacency, [field_key_i, field_key_j])
    strlen = attribute_gl.field_maps["geo_level_to_fips_code_length"][geodata.geo_level]

    # check directories
    check_keys!(dict_dirs, [:pl_94])
    for k in keys(dict_dirs)
        dict_dirs[k] = check_path(dict_dirs[k], false)
    end

    # add dummy weight and generate graph dictionary
    df_adjacency[:, :weight] = ones(nrow(df_adjacency))
    dict_graph = prepare_sparse_adjmat(df_adjacency, field_key_i, field_key_j, :weight);

    # using the graph data, initialize
    df_sim = copy(dict_graph["vertex_id"])
    df_sim[!, geodata.geo_key] = clean_geo_id.(df_sim[:, :vertex_name], strlen)
    select!(df_sim, Not(:vertex_name))

    ##  get component data sets
    df_pld = get_pl_data(geodata, attribute_gl, "csv", dict_dirs[:pl_94], "")

    # perform merges of data to build m
    df_sim = leftjoin(df_sim, df_pld, on = [geodata.geo_key])

    dl_pl = 0

    return (dict_graph, df_sim)
end
