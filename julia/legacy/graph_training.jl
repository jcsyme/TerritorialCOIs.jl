#note: from http://jpfairbanks.net/doc/slides/agtjulia.pdf
abstract type GraphMatrix{T} end
abstract type Adjacency{T} <: GraphMatrix{T} end
abstract type Laplacian{T} <: GraphMatrix{T} end
#seems to be similar to a class
struct CombinatorialAdjacency{T, S, V} <: Adjacency{T}
    A::S
    D::V
end

function NormalizedAdjacency(adjmat::CombinatorialAdjacency)
    sf = adjmat.D.^(-1/2)
    return NormalizedAdjacency(adjmat, sf)
end

function StochasticAdjacency(adjmat::CombinatorialAdjacency)
    sf = adjmat.D.^(-1)
    return StochasticAdjacency(adjmat, sf)
end

function AveragingAdjacency(adjmat::CombinatorialAdjacency)
    sf = adjmat.D.^(-1)
    return AveragingAdjacency(adjmat, sf)
end

function PunchedAdjacency(adjmat::CombinatorialAdjacency)
    perron = sqrt.(adjmat.D)/norm(sqrt.(adjmat.D))
    return PunchedAdjacency(NormalizedAdjacency(adjmat), perron)
end


##  PAGE 2

arrayfunctions = (:eltype, :length, :ndims, :size, :strides)

for f in arrayfunctions
    @eval $f(a::GraphMatrix) = $f(a.A)
end

issymmetric(a::GraphMatrix) = issymetric(a.A)
size(a::GraphMatrix, i::Integer) = size(a.A, i)
issymmetric(a::StochasticAdjacency) = false
issymmetric(a::StochasticAdjacency) = false

function mul!(Y, adjmat::PunchedAdjacency, x)
    y = adjmat.A * x
    Y[:] = y - dot(adjmat.perron, y) * adjmat.perron
    return Y
end

function mul!(Y, lapl::Laplacian, B)
    mul!(Y, lapl.A, B)
    z = diag(lapl) .* B
    Y[:] = x - Y[:]
    return Y
end
