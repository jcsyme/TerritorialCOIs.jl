"""
ShapefileOperations contains operations for manipulating shapefiles that are shared across the districting package.

    - Requires GeometryOps
    - Requires Shapefile
    - Requires SupportFunctions
    


"""
#=
module ShapefileOperations

# load required modeules
using DataFrames
using Shapefile
# local modules
using SupportFunctions

# export functions and structures

export bbox_as_tuple
export get_bbox
export get_shp_centroids
export shapefile_point_to_array
export shapefile_point_to_tuple
export shape_to_array
export shape_to_tuple
export tuples_to_path
=#

##########################
###                    ###
###    BUILD MODULE    ###
###                    ###
##########################

"""
Retrieve a bounding box from Shapefile.Polygon `shape` as a tuple in the form of

(min_x, min_y, max_x, max_y)

Returns `nothing` if there is no information


# Constructs

```
bbox_as_tuple(
    shape::Shapefile.Polygon;
    try_inference::Bool = true
)::Union{Nothing, NTuple{4, Float64}}
```

# Function Arguments

- `shape`: `Shapefile.Polygon` to get bounding box for


# Keyword Arguments

- `try_inference`: if `true`, if the `shape.MBR` property is missing, tries to call `get_bbox` to infer the bounding box
"""
function bbox_as_tuple(
    shape::Shapefile.Polygon;
    try_inference::Bool = true
)::Union{Nothing, NTuple{4, Float64}}

    if !isa(shape.MBR, Nothing)
        out = (
            shape.MBR.left,
            shape.MBR.bottom,
            shape.MBR.right,
            shape.MBR.top
        )
    elseif try_inference
        try
            out = get_bbox(shape)
        catch e
            out = nothing
        end
    end

    return out
end



"""
Convert a Shapefile.Polygon to an array

##  Constructs

```
shape_to_array(
    shape::Shapefile.Polygon; 
    concatenate_q::Bool = true
)
```

##  Function Arguments

- `shape`: Shapefile polygon to convert


##  Keyword Arguments

- `concatenate_q`: concatenate outputs?
"""
function shape_to_array(
    shape::Shapefile.Polygon; 
    concatenate_q::Bool = true
)
    out = shapefile_point_to_array.(collect(shape.points))
    out = concatenate_q ? hcat(out...) : out

    return out
end


##  convert points to array
function shapefile_point_to_array(
    point::Shapefile.Point;
    rnd_digits::Union{Int64, Nothing} = nothing
)
    out = isa(rnd_digits, Nothing) ? [point.x, point.y] : [round(point.x; digits = rnd_digits), round(point.y; digits = rnd_digits)]
    return out
end

##  convert points to a list of tuples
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


##  return a bounding box tuple derived from available points
"""
Get a bounding box from a list of tuples in the form of

(min_x, min_y, max_x, max_y)

# Constructs

```
get_bbox(tuples::Array{Tuple{Float64,Float64},1})
```

```
get_bbox(mat::Matrix{Float64})
```

```
get_bbox(shape::Shapefile.Polygon)
```

Takes either an array of tuples or an input Matrix. If inputting a Matrix, should be `2 x n` for `n` the number of points.

"""
function get_bbox(tuples::Array{Tuple{Float64,Float64},1})
    dims = hcat(collect.(tuples)...)
    return (
        minimum(dims[1, :]),
        minimum(dims[2, :]),
        maximum(dims[1, :]),
        maximum(dims[2, :])
    )
end
function get_bbox(mat::Matrix{Float64})

    return (
        minimum(mat[1, :]),
        minimum(mat[2, :]),
        maximum(mat[1, :]),
        maximum(mat[2, :])
    )
end
function get_bbox(shape::Shapefile.Polygon)

    mat = shape_to_array(shape)

    return (
        minimum(mat[1, :]),
        minimum(mat[2, :]),
        maximum(mat[1, :]),
        maximum(mat[2, :])
    )
end



##  basic dispatch, using an already-loaded table
function get_shp_centroids(
    table_shp::Shapefile.Table,
    field_geo_key::Symbol
)
    # get shapes + centroids
    shapes = Shapefile.shapes(table_shp)
    #point_tuples = shape_to_tuple.(shapes)
    #centroids = tuple_mean.(point_tuples)

    # build output dataframe
    vec = getproperty(table_shp, field_geo_key)
    centroids = hcat(collect.(centroid.(shapes))...)    # centroid() from GeometryOps
    df_out = DataFrame(
        field_geo_key => vec,
        :centroid_x => centroids[1, :],
        :centroid_y => centroids[2, :]
    )

    # check for missing
    total_missing = sum(missing .=== vec)
    if total_missing == 0
        df_out[!, field_geo_key] = convert.(String, df_out[!, field_geo_key])
    end

    return df_out
end

#end
