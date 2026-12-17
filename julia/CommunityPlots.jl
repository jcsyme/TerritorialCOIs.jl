"""
Filter centroids
"""
function filter_centroids(
    df_centroids::DataFrame,
    vec_fips_counties_keep::Vector{String};
    graph::Union{SFGraph, Nothing} = graph,
    geodata::CensusStateGeoDataset = geo_dataset,
    reindex_vertices::Bool = true,
)
    counties_fips_keep = ["$(geodata.state_fips)$(x)" for x in vec_fips_counties_keep]
    regexes_counties_keep = [
        Regex("^$(x)(\\d*\$)")
        for x in counties_fips_keep
    ]

    # build plotting data frame
    df_centroids_plot = filter(
        x -> !all(
            isa.(
                match.(
                    regexes_counties_keep, x[geodata.key_geo]
                ), 
                Nothing
            )
        ),
        df_centroids
    );
    
    
    # add in vertex id
    if !isa(graph, Nothing)
        
        # add in vertices
        leftjoin!(
            df_centroids_plot,
            rename(graph.vertices, graph.field_vertex_name => geodata.key_geo),
            on = [geo_dataset.key_geo],
        ) 
        
        # filter edges
        all_vertices = sort(unique(df_centroids_plot[:, graph.field_vertex_id]))
        df_edges = copy(graph.edges)

        # two stage filtering
        filter!(
            x -> (x[graph.field_vertex_i] in all_vertices),
            df_edges,
            #graph.edges,
            #on = graph.field_vertex_id => graph.field_vertex_i
        )
        filter!(
            x -> (x[graph.field_vertex_j] in all_vertices),
            df_edges,
        )
        dropmissing!(df_edges)
        
        
        # reindex vertices?
        dict_edges_rev = nothing
        dict_vertices_rev = nothing
        if reindex_vertices
            
            all_edges = sort(unique(df_edges[:, graph.field_edge_id]))
            
            # store new indicies in dictionaries
            dict_edges = Dict(
                zip(
                    all_edges,
                    collect(1:length(all_edges))
                )
            )
            dict_edges_rev = Dict(
                zip(
                    collect(1:length(all_edges)),
                    all_edges
                )
            )
            dict_vertices = Dict(
                zip(
                    all_vertices,
                    collect(1:length(all_vertices))
                )
            )
            dict_vertices_rev = Dict(
                zip(
                    collect(1:length(all_vertices)),
                    all_vertices,
                )
            )
            

            
            ##  UPDATE OUTPUT DATAFRAMES WITH NEW INDICES
            
            # replace vertex id in vertices
            df_centroids_plot[!, graph.field_vertex_id] = get.(
                (dict_vertices, ),
                df_centroids_plot[:, graph.field_vertex_id],
                nothing
            )
            
            # replace vertex id in edges
            for field in [graph.field_vertex_i, graph.field_vertex_j]
                df_edges[!, field] = get.(
                    (dict_vertices, ),
                    df_edges[:, field],
                    nothing
                )
            end
            
            # replace edge id in edges
            df_edges[!, graph.field_edge_id] = get.(
                (dict_edges, ),
                df_edges[:, graph.field_edge_id],
                nothing
            )
        end
    end
 
    sort!(df_centroids_plot, [graph.field_vertex_id])
    format_edge_ij_df!(df_edges, graph) # ensure edges are properly ordered
    
    tup_out = df_centroids_plot, df_edges, dict_edges_rev, dict_vertices_rev
    
    return tup_out
end



"""
Ensure that vertex_i < vertex_j in the input edge dataframe
"""
function format_edge_ij_df!(
    df_edges::DataFrame,
    graph::SFGraph;
)
    
    col_i = minimum.(eachrow(df_edges[:, [graph.field_vertex_i, graph.field_vertex_j]]))
    col_j = maximum.(eachrow(df_edges[:, [graph.field_vertex_i, graph.field_vertex_j]]))
    
    df_edges[!, graph.field_vertex_i] = col_i
    df_edges[!, graph.field_vertex_j] = col_j
    
    return nothing
end



"""Get bounds for plotting a graph
"""
function get_graph_plot_bounds(
    vec_centroid_tups::Vector{Tuple{Float64, Float64}},
    shapes_plot::Vector;#{Vector{Point{2, Float32}}};
    marginal_expansion_factor_x::Float64 = 0.05,
    marginal_expansion_factor_y::Float64 = 0.05
)
    # get centroid ranges
    x_range_centroids = [x[1] for x in vec_centroid_tups]
    y_range_centroids = [x[2] for x in vec_centroid_tups]
    
    # get shape ranges
    range_shapes = vcat(shapes_plot...)
    x_range_shapes = [x[1] for x in range_shapes]
    y_range_shapes = [x[2] for x in range_shapes]
    
    # get bounds from data
    x_min = minimum([minimum(x_range_centroids), minimum(x_range_shapes)])
    x_max = maximum([maximum(x_range_centroids), maximum(x_range_shapes)])
    y_min = minimum([minimum(y_range_centroids), minimum(y_range_shapes)])
    y_max = maximum([maximum(y_range_centroids), maximum(y_range_shapes)])
    
    # expand as needed
    x_delta = (x_max - x_min)*marginal_expansion_factor_x
    x_max += x_delta
    x_min -= x_delta
    
    y_delta = (y_max - y_min)*marginal_expansion_factor_y
    y_max += y_delta
    y_min -= y_delta
    
    bounds_out = (x_min, x_max, y_min, y_max)
    
    return bounds_out
end



"""
Extract shapefiles from `table_shapes` that match geo keys in `all_key_vals`
"""
function get_shapes_by_key_geo(
    table_shapes::Shapefile.Table,
    all_key_vals::Vector{String};
    geodata::CensusStateGeoDataset = geo_dataset,
)
    
    # key values to export (FIPS codes)
    key_vals_out = getproperty(table_shapes, geodata.key_geo_by_year)
    
    inds = [
        findall(x -> (x == y), key_vals_out)[1]
        for y in all_key_vals
    ]
    
    # get shapes
    shapes_out = Shapefile.shapes(table_shapes)
    shapes_out = shape_to_tuple.(shapes_out)
    shapes_out = [Point2f.(x) for x in shapes_out[inds]]#Point2f.(shapes_out[inds])
    
    
    out = (shapes_out, key_vals_out[inds])
    
    return out
end



"""
"""
function simple_graph_from_data(
    df_centroids_plot::DataFrame,
    df_edges::DataFrame,
    graph::SFGraph;
    offset::Int64 = 1,
)
    n = nrow(df_centroids_plot)

    A = sparse(
        df_edges[:, graph.field_vertex_i] .+ offset,
        df_edges[:, graph.field_vertex_j] .+ offset,
        ones(nrow(df_edges)),
        n,
        n
    );

    A = A + transpose(A) - diagm(diag(A));
    graph_out = SimpleGraph(A)
    
    return graph_out
end
