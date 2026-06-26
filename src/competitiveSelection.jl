module CompetitiveSelection

# using StaticArrays
using ElasticArrays
using DataFrames
using Distances
using Statistics, StatsBase, LinearAlgebra, SparseArrays
using DifferentialEquations
using Dierckx, QuadGK
using Interpolations
# using DiffEqOperators
using LsqFit, StatsBase
using Distributions, Optim, LineSearches
using Random
include("dataStructuring.jl")
using .DataStructuring
include("analysisTools.jl")
using .AnalysisTools
using Parameters
using JLD2

# ---- API -----
# theory function exports
export fLogistic
# simulation and PDE exports
export VFreqspace, evolvePopSim
# analysis exports
export fitLogGrowth

# struct Variant{T<:Real}
#     x_t::Vector{T}
#     _t::Vector{T}
# end
# Variant(N::Real) = Variant([n0,], [0.,])

# abstract type Model end
# abstract type StochasticSelectionModel <: Model end

abstract type GrowthModel end

abstract type SelectionModel end

struct GaussianSelectionModel <: SelectionModel
    s::Float64
    σ::Float64
    q::Float64
end

struct ExponentialSelectionModel <: SelectionModel
    s::Float64
    q::Float64
end

struct GammaSelectionModel <: SelectionModel
    s::Float64
    σ::Float64
    q::Float64
end

struct FixedSelectionModel <: SelectionModel
    s::Float64
    q::Float64
end

struct FreeFixedModel <: SelectionModel
    s::Float64
    q::Float64
end

struct FixedSizeGrowthModel <: GrowthModel 
    selection::SelectionModel
end

struct UnconstrainedGrowthModel <: GrowthModel
    selection::SelectionModel
end

include("simEvolver.jl")
include("pdeEvolver.jl")
include("scientist.jl")


end

