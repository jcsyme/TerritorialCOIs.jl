

using CSV
using DataFrames
using Dates
using Distributed
using GeoInterface
using GeometryOps
using Graphs
using IGraphs      # Pkg.add(url = "https://github.com/JuliaGraphs/IGraphs.jl.git")
using LatinHypercubeSampling
using Libdl
using LinearAlgebra
using Plots
using SharedArrays
using Shapefile
using SparseArrays
using Statistics
using SQLite
using XLSX



include("SupportFunctions.jl")
include("COIDataStructures.jl")
include("SimilarityFieldObjects.jl")
include("SimilarityFunctions.jl")
include("CensusGeoFunctions.jl")
include("GetCensusCOIs.jl")
include("iGraphCInterfaces.jl")
include("iGraphCInterfacesParallel.jl")
include("ShapefileOperations.jl")
include("InferAdjacencies.jl")
include("SQLFunctions.jl")
include("ExploratoryCommunities.jl")
include("GraphPartitionSimilarities.jl")





