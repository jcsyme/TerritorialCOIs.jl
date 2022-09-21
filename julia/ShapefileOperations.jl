"""
ShapefileOperations contains operations for manipulating shapefiles that are shared across the districting package.

    - Requires SupportFunctions

"""
module ShapefileOperations

# load required modeules
using DataFrames
using Shapefile
# local modules
using SupportFunctions

# export functions and structures
export get_shp_centroids
export shapefile_point_to_tuple
export shape_to_tuple
export tuples_to_path


##########################
###                    ###
###    BUILD MODULE    ###
###                    ###
##########################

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


##  basic dispatch, using an already-loaded table
function get_shp_centroids(
    table_shp::Shapefile.Table,
    field_geo_key::Symbol
)
    # get shapes + centroids
    shapes = Shapefile.shapes(table_shp)
    point_tuples = shape_to_tuple.(shapes)
    centroids = tuple_mean.(point_tuples)

    # build output dataframe
    vec = getproperty(table_shp, field_geo_key)
    centroids = hcat(tuple_mean.(point_tuples)...)
    df_out = DataFrame(
        field_geo_key => vec,
        :centroid_x => centroids[1, :],
        :centroid_y => centroids[2, :]
    )

    return df_out
end

end
