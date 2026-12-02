using InvertibleJansensLinkage
using InvertibleJansensLinkage: speeds, curvatures, exterior_angles, bottom_indices,
    _trapz_mean, _locus_interp,
    metric_ground_speed_variance, metric_ground_speed_mean, metric_ground_potential,
    metric_ground_rmse, metric_ground_angle_range, metric_ground_speed_cv,
    metric_locus_elastic_energy, metric_crank_ground_begin, metric_crank_ground_end
using Test
using StaticArrays
using FastGaussQuadrature: gausslegendre
using ForwardDiff
using IntervalSets
using StableRNGs
using JSON
using Aqua
using Colors: Colors

@testset "InvertibleJansensLinkage" begin
    include("core.jl")
    include("metric.jl")
    include("reversal.jl")
    include("visualization.jl")
    include("results.jl")
    include("aqua.jl")
end
