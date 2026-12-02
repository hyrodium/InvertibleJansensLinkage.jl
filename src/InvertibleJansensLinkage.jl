"""
    InvertibleJansensLinkage

Tools to compute, evaluate and draw Theo Jansen's linkage (13 parameters
`a`–`m`), and to reverse its walking direction by moving only the ground
pivot `P3 = (a, l)`.

The same linkage walks both forward and backward, switched by moving a single
ground pivot: see [`INVERTIBLE_HOLY_NUMBERS_FORWARD`](@ref) and
[`INVERTIBLE_HOLY_NUMBERS_REVERSE`](@ref).
"""
module InvertibleJansensLinkage

using FastGaussQuadrature: gausslegendre
using FixedPointNumbers: N0f8
using ForwardDiff
using IntervalSets
using LinearAlgebra: norm
using Luxor
using QuadraticOptimizer: optimize_qfm!
using Random
using Colors
using ColorVectorSpace
using StaticArrays

include("core.jl")
include("constants.jl")
include("metric.jl")
include("reversal.jl")
include("visualization.jl")

# Core
export Linkage, LinkagePosition, LinkageLocus, BBox
export cci, set_P3, rotate_linkage

# Constants
export HOLY_NUMBERS, INVERSE_HOLY_NUMBERS
export INVERTIBLE_HOLY_NUMBERS_FORWARD, INVERTIBLE_HOLY_NUMBERS_REVERSE

# Direction reversal
export find_direction_reversal, find_direction_forward, optimize_ground_point

# Metrics (those used by the reproduction scripts)
export metric_area, metric_flatness, metric_height, metric_stride, metric_lift_height
export metric_apex_curvature, metric_left_curvature, metric_boundary_curvature
export find_minimum_y, find_minimum_y_interval

# Visualization
export draw, LinkageAppearance, MultipleLinkageAppearance

end
