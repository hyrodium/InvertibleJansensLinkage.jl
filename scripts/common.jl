# Experiment-specific pieces shared by 01_search.jl and 02_figures.jl:
# the evaluation profile, the composite energy and its weights, and the
# shape -> (forward, reverse) pipeline.

using InvertibleJansensLinkage
using StaticArrays
using IntervalSets
using StableRNGs
using Random: Xoshiro
using JSON

const RESULTS_DIR = joinpath(@__DIR__, "results")
const FIGURES_DIR = joinpath(@__DIR__, "figures")

# Width of the ground-contact phase, in crank angle.
const THETA_WIDTH = deg2rad(140)

# --- Reference values of HOLY_NUMBERS at THETA_WIDTH (forward, and its own reversal) ---
const REF_FLATNESS = 0.0204
const REF_HEIGHT_MISMATCH = 1.498
const REF_STRIDE = 52.0
const REF_LIFT = 16.57
const REF_BOUNDARY_CURV = 0.0218
const REF_AREA = 674.86
const REF_LINK_MEAN = 47.94
const MARGIN_X = 9.0          # keep the locus right of the crank center (mirrored legs)
const REF_APEX_CURV_FWD = 0.0043
const REF_APEX_CURV_REV = 0.0944
const REF_LEFT_CURV_FWD = 4.28
const REF_LEFT_CURV_REV = 11.23

# Weight of the term pulling the reverse ground height toward the forward one.
const LAMBDA_HEIGHT = 0.15

# Seed of the `Xoshiro` RNG used inside every shape evaluation (see `evaluate_linkages`).
const EVAL_SEED = 999

# Energy returned for shapes that cannot be evaluated.
const PENALTY = 1e4

"""
Metrics of one walking direction, at `THETA_WIDTH`.
"""
struct Profile
    linkage::Linkage
    flatness::Float64
    height::Float64
    stride::Float64
    lift::Float64
    apex_curv::Float64
    boundary_curv::Float64
    area::Float64
    min_x::Float64
    left_curv::Float64
end

"""
    build(shape, p, m)

Linkage with link lengths `shape = (b, …, k)`, ground pivot `p = (a, l)` and crank `m`.
"""
function build(shape::SVector{10,Float64}, p::SVector{2,Float64}, m::Float64)
    Linkage(p[1], shape[1], shape[2], shape[3], shape[4], shape[5], shape[6], shape[7], shape[8], shape[9], shape[10], p[2], m)
end

shape_of(l::Linkage) = SVector(l.b, l.c, l.d, l.e, l.f, l.g, l.h, l.i, l.j, l.k)

function profile(linkage::Linkage)
    locus = LinkageLocus(linkage)
    I = find_minimum_y_interval(linkage, THETA_WIDTH)
    t0, t1 = leftendpoint(I), rightendpoint(I)
    height = metric_height(locus, t0, t1)
    Profile(
        linkage,
        metric_flatness(locus, t0, t1),
        height,
        metric_stride(linkage, t0, t1),
        metric_lift_height(locus, height),
        metric_apex_curvature(linkage),
        metric_boundary_curvature(linkage, t0, t1),
        abs(metric_area(locus)),
        minimum(p[1] for p in locus.points),
        metric_left_curvature(linkage),
    )
end

mean_link_length(l::Linkage) = sum(shape_of(l)) / 10

"""
    energy(pf::Profile, pr::Profile)

Composite energy of a forward/reverse pair. Lower is better.
"""
function energy(pf::Profile, pr::Profile)
    e = 0.0
    e += pf.flatness / REF_FLATNESS
    e += 6 * pr.flatness / REF_FLATNESS
    e += 2 * abs(pf.height - pr.height) / REF_HEIGHT_MISMATCH
    e += 2 * max(0.0, (REF_STRIDE - pf.stride) / REF_STRIDE) - 0.3 * min(0.5, max(0.0, (pf.stride - REF_STRIDE) / REF_STRIDE))
    e += 2 * max(0.0, (REF_STRIDE - pr.stride) / REF_STRIDE) - 0.3 * min(0.5, max(0.0, (pr.stride - REF_STRIDE) / REF_STRIDE))
    e += 4 * max(0.0, (REF_LIFT - pf.lift) / REF_LIFT)
    e += 4 * max(0.0, (REF_LIFT - pr.lift) / REF_LIFT)
    e += min(6.0, pf.apex_curv / REF_APEX_CURV_FWD)
    e += min(6.0, pr.apex_curv / REF_APEX_CURV_REV)
    e += 3 * pf.boundary_curv / REF_BOUNDARY_CURV
    e += 3 * pr.boundary_curv / REF_BOUNDARY_CURV
    e += 1.5 * max(0.0, (REF_AREA - pf.area) / REF_AREA) - 0.5 * min(0.5, max(0.0, (pf.area - REF_AREA) / REF_AREA))
    e += 1.5 * max(0.0, (REF_AREA - pr.area) / REF_AREA) - 0.5 * min(0.5, max(0.0, (pr.area - REF_AREA) / REF_AREA))
    e += 6 * max(0.0, (MARGIN_X - pf.min_x) / MARGIN_X)
    e += 6 * max(0.0, (MARGIN_X - pr.min_x) / MARGIN_X)
    e += min(10.0, 1.5 * max(0.0, (pf.left_curv - REF_LEFT_CURV_FWD) / REF_LEFT_CURV_FWD))
    e += min(10.0, 2.0 * max(0.0, (pr.left_curv - REF_LEFT_CURV_REV) / REF_LEFT_CURV_REV))
    e += 0.3 * (mean_link_length(pf.linkage) - REF_LINK_MEAN) / REF_LINK_MEAN
    return e
end

"""
    evaluate_linkages(shape, p_fwd, m) -> Union{Nothing, Tuple{Profile,Profile}}

Shape -> forward/reverse pair:

1. optimize the forward ground pivot, warm-started from `p_fwd`;
2. reverse the walking direction with `find_direction_reversal`;
3. optimize the reverse ground pivot, with a penalty pulling its ground height
   toward the forward one.

A fresh `Xoshiro(EVAL_SEED)` is used on every call, so the result is a pure
function of the arguments. (QFM in `01_search.jl` needs a deterministic
objective.) `Xoshiro` rather than `StableRNG` is used because this is the
stream that produced `INVERTIBLE_HOLY_NUMBERS_FORWARD/REVERSE`; see the header
of `01_search.jl`. Returns `nothing` if the warm start walks in the wrong direction.
"""
function evaluate_linkages(shape::SVector{10,Float64}, p_fwd::SVector{2,Float64}, m::Float64)
    rng = Xoshiro(EVAL_SEED)
    linkage_fwd0 = build(shape, p_fwd, m)
    sign(metric_area(LinkageLocus(linkage_fwd0))) > 0 || return nothing

    linkage_fwd = optimize_ground_point(linkage_fwd0, THETA_WIDTH; rng, delta=0.3, n_init=6, n_iter=15, n_restarts=2)
    target_y = find_minimum_y(linkage_fwd)[2]
    height_penalty(l) = LAMBDA_HEIGHT * (find_minimum_y(l)[2] - target_y)^2

    raw_rev = find_direction_reversal(linkage_fwd)
    linkage_rev = optimize_ground_point(raw_rev, THETA_WIDTH; rng, delta=0.3, n_init=6, n_iter=15, n_restarts=2, extra_penalty=height_penalty)

    return profile(linkage_fwd), profile(linkage_rev)
end

linkage_dict(l::Linkage) = (; (name => getfield(l, name) for name in fieldnames(Linkage))...)

function linkage_from_dict(d)
    Linkage(SVector{13,Float64}([d[string(name)] for name in fieldnames(Linkage)]))
end

"""
JSON-ready summary of a forward/reverse pair.
"""
function pair_summary(pf::Profile, pr::Profile; E=energy(pf, pr))
    (;
        theta_width = THETA_WIDTH,
        energy = E,
        flatness_forward = pf.flatness,
        flatness_reverse = pr.flatness,
        height_forward = pf.height,
        height_reverse = pr.height,
        height_mismatch = abs(pf.height - pr.height),
        stride_forward = pf.stride,
        stride_reverse = pr.stride,
        lift_forward = pf.lift,
        lift_reverse = pr.lift,
        apex_curvature_forward = pf.apex_curv,
        apex_curvature_reverse = pr.apex_curv,
        boundary_curvature_forward = pf.boundary_curv,
        boundary_curvature_reverse = pr.boundary_curv,
        area_forward = pf.area,
        area_reverse = pr.area,
        min_x_forward = pf.min_x,
        min_x_reverse = pr.min_x,
        left_curvature_forward = pf.left_curv,
        left_curvature_reverse = pr.left_curv,
        linkage_forward = linkage_dict(pf.linkage),
        linkage_reverse = linkage_dict(pr.linkage),
    )
end

write_json(path, x) = open(io -> JSON.json(io, x; pretty=2), path, "w")
