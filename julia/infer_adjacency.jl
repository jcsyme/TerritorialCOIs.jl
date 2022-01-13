using DataFrames
using Shapefile


##  take a sparse adjacency data frame and convert it to a dictionary with keys for each vertice and values returning the set of all vertices it is adjacent to
function adjmat_to_adjdict(df_adj::DataFrame, field_i::Symbol, field_j::Symbol)

    all_verts = collect(union(Set(df_adj[:, field_i]), Set(df_adj[:, field_j])))
    df_adjself = DataFrame(field_i => all_verts, field_j => all_verts)

    # create set of adjacency that is complete in each column (so that i<->j and j<->i are present)
    df_adj2 = copy(df_adj)
    rename!(df_adj2, Dict(field_i => field_j, field_j => field_i))
    df_adjcomplete = vcat(df_adj, df_adj2, df_adjself)
    df_adjcomplete = unique(df_adjcomplete);

    # create the dictionary (field_i or field_j would work since the data frame is "complete") by looping over data frame groups
    gb = groupby(df_adjcomplete, field_i)
    dict_gb = Dict()
    for ((k, ), df) in pairs(gb)
        dict_gb[k] = df[:, field_j]
    end

    return dict_gb
end

##  use this to do a partial join (map CBG GEOIDs to sets of block indices for the get_adjacency_nested algorithm)
function adjmat_to_partial_adjdict_with_subunits(df_adj::DataFrame, df_subunits::DataFrame, field_i::Symbol, field_j::Symbol, field_subunit_key::Symbol, field_subunit_parent::Symbol)

    #
    # df_subunits should be long by an identifier of the subunit (e.g., the shape index) and an identifier (field_subunit_parent) that can merge into df_adjcomplete on field_j
    # 'adjmat_to_partial_adjdict_with_subunits' returns a dictionary of the parent unit (e.g., block group GEO ID) to the shape index of the subunit (e.g., block index in shapefile table)
    # this return type is used in the nested adjacency algorithm to significantly reduce time
    #

    all_verts = collect(union(Set(df_adj[:, field_i]), Set(df_adj[:, field_j]), Set(df_subunits[:, field_subunit_parent])))
    df_adjself = DataFrame(field_i => all_verts, field_j => all_verts)

    # create set of adjacency that is complete in each column (so that i<->j and j<->i are present)
    df_adj2 = copy(df_adj)
    rename!(df_adj2, Dict(field_i => field_j, field_j => field_i))
    df_adjcomplete = vcat(df_adj, df_adj2, df_adjself)
    df_adjcomplete = unique(df_adjcomplete);
    df_adjcomplete = innerjoin(df_adjcomplete, df_subunits, on = field_j => field_subunit_parent)
    df_adjcomplete = df_adjcomplete[:, [field_i, field_subunit_key]]

    # create the dictionary (field_i or field_j would work since the data frame is "complete") by looping over data frame groups
    gb = groupby(df_adjcomplete, field_i)
    dict_gb = Dict()
    for ((k, ), df) in pairs(gb)
        dict_gb[k] = Set(df[:, field_subunit_key])
    end

    return dict_gb
end

##  assign_property_from_row_index will loop over data from columns that are assumed to contain tow-index for shp_table
function assign_property_from_row_index(df_in::DataFrame, shp_table::Shapefile.Table, field_id_vertices::Symbol, field_id_vertices_out::Symbol)

    fields_available = Shapefile.propertynames(shp_table)

    if field_id_vertices in fields_available

        fields_keep = []
        fields_loop = names(df_in)
        vec_property = Shapefile.getproperty(shp_table, field_id_vertices)
        for i in 1:length(fields_loop)
            field_out = Symbol("$(field_id_vertices_out)_$(Char(104 + i))")
            df_in[:, field_out] = vec_property[df_in[:, Symbol(fields_loop[i])]]
            push!(fields_keep, field_out)
        end

        df_in = df_in[:, fields_keep]

    else
        print("*\tNOTE: Field $(field_id_vertices) not found in shapefile. Generic row indexing will be returned instead.\n")

        dict_rnm = Dict([(Symbol(names(df_in)[i]), Symbol("shp_row_index_$(Char(104 + i))")) for i in 1:size(df_in)[2]])
        rename!(df_in, dict_rnm)
    end

    return df_in

end

#
function check_bbox(d1::NTuple{4,Float64}, d2::NTuple{4,Float64})

    #d1 = hcat(collect.(tuples_points_1)...)
    #d2 = hcat(collect.(tuples_points_2)...)

    #dimensions for box 1
    x11 = d1[1]
    x12 = d1[3]
    y11 = d1[2]
    y12 = d1[4]
    #dimensions for box2
    x21 = d2[1]
    x22 = d2[3]
    y21 = d2[2]
    y22 = d2[4]
    #check
    return (x12 >= x21) & (x22 >= x11) & (y12 >= y21) & (y22 >= y11)
end


# get the adjacency matrix from polygons
function get_adjacency(tuples_shapes::Array{Array{Tuple{Float64,Float64},1},1}, bboxes::Array{NTuple{4,Float64},1}, reporting_interval::Int64)

    if reporting_interval <= 0
        error("Invalid reporting interval '$(reporting_interval)'--it must be a positive integer.")
    end

    print("\nStarting inference of planar adjacency matrix:\n")

    t0 = time()
    #initialize dynamic list of shapes, number of edges, and dynamic count of edges that are accounted for
    dict_shapes = Dict()
    dict_shape_edges = Dict()#Dict(zip(1:length(tuples_shapes), length.(tuples_shapes)))
    dict_counts = Dict([(m, 0) for m in 1:length(tuples_shapes)])

    list_adj = []
    #initialize index
    i = 1#131960#0
    n = length(tuples_shapes)
    n2 = 10000

    #iterate
    while i <= n

        # polygons that have been previously evaluated but have edges unaccounted for
        keys_loop = collect(keys(dict_shape_edges))

        # initialize length of edges in dictionary for i
        dict_shape_edges[i] = length(tuples_shapes[i]) - 1

        init_tp_i = true
        tp_i = ()

        #loop over all polygons with some edges unaccounted for
        for k in keys_loop
            if check_bbox(bboxes[k], bboxes[i])

                # build tuple paths, which give edges, only if there's some k with a potential bounding box
                if init_tp_i
                    tp_i = tuples_to_path(tuples_shapes[i], false, true)
                    init_tp_i = false
                end
                tp_k = tuples_to_path(tuples_shapes[k], true, true)

                # get intersection of edges assuming they're all unique
                cap = intersect(tp_i, tp_k)
                n_edges = length(cap)

                # if any edges intersect, they're adjecent; (1) add to adjacency list and (2) update dictionaries
                if n_edges > 0
                    push!(list_adj, (k, i))
                    # loop over k, i to update running counts of edges that are accounted for
                    for m in [i, k]
                        # add edges, then check to see if all edges have been accounted for
                        dict_counts[m] += n_edges
                        # clear m (i or k) from running counts + dict_shape_eedges to reduce outer loop
                        if dict_counts[m] == dict_shape_edges[m]
                            pop!(dict_counts, m)
                            pop!(dict_shape_edges, m)
                        end
                    end
                end
            end
        end


        if (i%reporting_interval) == 0
            print("\tIndex $(i) complete. Length of dict_counts = $(length(dict_counts))\n")
            #next stage
            if (i%(reporting_interval*5)) == 0
                print("Total time: $(round((time() - t0)/60; digits = 2)) minutes\n")
            end
        end
        #move to next shape
        i += 1
    end

    print("\n*\tAdjacency matrix complete in $(round((time() - t0)/60; digits = 2)) minutes.\n")

    return list_adj
end

##  get the adjacency matrix from nested polygons
function get_adjacency_nested(tuples_shapes::Array{Array{Tuple{Float64,Float64},1},1}, bboxes::Array{NTuple{4,Float64},1}, dict_parent_unit_to_indices::Dict{String, Set{Int64}}, parent_units_indexed::Array{String, 1}, reporting_interval::Int64)

    ##  validation checks

    # reporting inteval must be positive
    if reporting_interval <= 0
        error("Invalid reporting interval '$(reporting_interval)'--it must be a positive integer.")
    end
    # the dictionary *must* include values for every parent unit
    if !issubset(Set(parent_units_indexed), Set(keys(dict_parent_unit_to_indices)))
        error("Invalid dict_parent_unit_to_indices: missing keys. Check to ensure that every value in parent_units_indexed has a key in dict_parent_unit_to_indices.")
    end
    # check values to ensure that every index is associated with some key
    avail_vals = union(collect(values(dict_parent_unit_to_indices))...)
    if !issubset(Set(Int64.(1:length(tuples_shapes))), avail_vals)
        error("Invalid dict_parent_unit_to_indices: missing values. Ensure that every index in tuple_shapes is associated with a key in dict_parent_unit_to_indices.")
    end


    print("\nStarting inference of planar adjacency matrix:\n")

    t0 = time()
    #initialize dynamic list of shapes, number of edges, and dynamic count of edges that are accounted for
    dict_shapes = Dict()
    dict_shape_edges = Dict()#Dict(zip(1:length(tuples_shapes), length.(tuples_shapes)))
    dict_counts = Dict([(m, 0) for m in 1:length(tuples_shapes)])
    keys_shape_edges = Set{Int64}([])

    list_adj = []
    #initialize index
    i = 1#131960#0
    n = length(tuples_shapes)
    n2 = 10000

    print("\nPre-ordering sets of key_loop indices...")
    # pre
    array_adjs = [dict_parent_unit_to_indices[x] for x in parent_units_indexed];
    print("Done.\n")
    print("\nStarting loop to identify adjacent vertices...")

    #iterate
    while i <= n
        keys_loop = intersect(keys_shape_edges, array_adjs[i])
        if (i%reporting_interval == 0)
            print("\n\t(Number of potential vertices = $(length(keys_loop)))")
        end
        # initialize length of edges in dictionary for i
        dict_shape_edges[i] = length(tuples_shapes[i]) - 1
        push!(keys_shape_edges, i)

        init_tp_i = true
        tp_i = ()

        #loop over all polygons with some edges unaccounted for + for which adjacency is possible
        for k in keys_loop
            if check_bbox(bboxes[k], bboxes[i])

                # build tuple paths, which give edges, only if there's some k with a potential bounding box
                if init_tp_i
                    tp_i = tuples_to_path(tuples_shapes[i], false, true)
                    init_tp_i = false
                end
                tp_k = tuples_to_path(tuples_shapes[k], true, true)

                # get intersection of edges assuming they're all unique
                cap = intersect(tp_i, tp_k)
                n_edges = length(cap)

                # if any edges intersect, they're adjecent; (1) add to adjacency list and (2) update dictionaries
                if n_edges > 0

                    push!(list_adj, (k, i))

                    # loop over k, i to update running counts of edges that are accounted for
                    for m in [i, k]
                        #if m in keys(dict_counts)
                        # add edges, then check to see if all edges have been accounted for
                        dict_counts[m] += n_edges
                        # clear m (i or k) from running counts + dict_shape_eedges to reduce outer loop
                        if dict_counts[m] == dict_shape_edges[m]
                            pop!(dict_counts, m)
                            pop!(dict_shape_edges, m)
                            pop!(keys_shape_edges, m)
                        end

                    end
                end
            end
        end


        if (i%reporting_interval) == 0
            print("\tIndex $(i) complete. Length of dict_counts = $(length(dict_counts))\n")
            #next stage
            if (i%(reporting_interval*5)) == 0
                print("Total time: $(round((time() - t0)/60; digits = 2)) minutes\n")
            end
        end
        #move to next shape
        i += 1
    end

    print("\n*\tAdjacency matrix complete in $(round((time() - t0)/60; digits = 2)) minutes.\n")

    return list_adj
end

##  return a bounding box tuple derived from available points
function set_bbox(tuples::Array{Tuple{Float64,Float64},1})
    dims = hcat(collect.(tuples)...)
    return (minimum(dims[1, :]), minimum(dims[2, :]), maximum(dims[1, :]), maximum(dims[2, :]))
end

##  convert shapefile points to tuple (includes rounding option)
function shapefile_point_to_tuple(point::Shapefile.Point)
    return (point.x, point.y)
end
function shapefile_point_to_tuple(point::Shapefile.Point, rnd_digits::Int64)
    return (round(point.x; digits = rnd_digits), round(point.y; digits = rnd_digits))
end

##  convert Shapefile.Points to tuples
function shape_to_tuple(shape::Shapefile.Polygon)
    return shapefile_point_to_tuple.(collect(shape.points))
end

##  get paths (geometric edges) along polygon vertices
function tuples_to_path(shape_points::Array{Tuple{Float64, Float64}, 1}, rev::Bool, return_as_set::Bool = true)
    n = length(shape_points)
    if rev
        out = [(shape_points[n - i], shape_points[n - i - 1]) for i in 0:(n - 2)]
    else
        out = [(shape_points[i], shape_points[i + 1]) for i in 1:(n - 1)]
    end

    if return_as_set
        return Set(out)
    else
        return out
    end
end

##  read in the shape file, perform shapefile conversions, get the adjacency, and return a sparse adjacency dataframe
function infer_adjacency_matrix(
    fp_shp::String,
    field_id_vertices::Symbol,
    field_id_vertices_out::Symbol,
    reporting_interval::Int64,
    dict_parent_unit_to_indices::Dict{String, Set{Int64}} = Dict{String, Set{Int64}}(),
    parent_units_indexed::Array{String, 1} = Array{String, 1}()
)

    ispath(fp_shp) || error("File $(fp_shp) not found")

    print("\nReading shapefile...")
    # retrieve table, then check field
    table_shp = Shapefile.Table(fp_shp)
    print(" Done.\n")

    print("\nReading shapefile...")
    fields_available = Shapefile.propertynames(table_shp)
    shapes = Shapefile.shapes(table_shp)

    print("Generating tuples and bounding boxes...")
    tuples_shapes = shape_to_tuple.(shapes)
    bboxes_shapes = set_bbox.(tuples_shapes)
    print("Done.\n")

    # condition on speciication of dict_parent_unit_to_indices and parent_units_indexed to select function for the adjacency list
    if minimum([length(parent_units_indexed), length(dict_parent_unit_to_indices)]) == 0
        adj_list = get_adjacency(tuples_shapes, bboxes_shapes, reporting_interval)
    else
        adj_list = get_adjacency_nested(tuples_shapes, bboxes_shapes, dict_parent_unit_to_indices, parent_units_indexed, reporting_interval)
    end

    # format data frame out
    df_out = DataFrame(adj_list)
    df_out = assign_property_from_row_index(df_out, table_shp, field_id_vertices, field_id_vertices_out)

    return df_out
end
