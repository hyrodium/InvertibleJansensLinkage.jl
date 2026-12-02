# Search for INVERTIBLE_HOLY_NUMBERS_FORWARD / _REVERSE.
#
# Usage (from the repository root):
#     julia --project=scripts -e 'using Pkg; Pkg.instantiate()'
#     julia --project=scripts scripts/01_search.jl
#
# Writes
#     scripts/results/invertible_holy_numbers.json  (`center` and `qfm_best`)
#     scripts/results/holy_numbers_reversal.json    (HOLY_NUMBERS and its reversal)
#
# Method: the 10 link lengths `b`..`k` (`m = 15` fixed) are optimized with the
# Quadratic Fitting Method (QFM) around CENTER_SHAPE. Each shape is turned into
# a forward/reverse pair by moving only the ground pivot P3 = (a, l)
# (`evaluate_linkages` in common.jl) and scored with the composite `energy`.
#
# Reproducibility: this script reproduces INVERTIBLE_HOLY_NUMBERS_FORWARD/REVERSE
# bit for bit; these are the dimensions of the machine that was actually built.
# Two things are needed for that:
#   - the random streams that produced them: `MersenneTwister(RNG_SEED)` for
#     the initial QFM points and `Xoshiro(EVAL_SEED)` inside every evaluation.
#     Julia does not guarantee these streams across Julia versions.
#   - the dependency versions in the committed Manifest.toml. The search is
#     chaotic: rounding differences of ~1e-14 (e.g. from another ForwardDiff
#     version) lead QFM to a different optimum. ForwardDiff, StaticArrays and
#     IntervalSets are therefore pinned in scripts/Project.toml.
# The reversal of HOLY_NUMBERS below uses StableRNGs.

include(joinpath(@__DIR__, "common.jl"))
using QuadraticOptimizer: optimize_qfm
using Printf
using Random: MersenneTwister

# Seed of the `MersenneTwister` RNG that samples the initial QFM points.
const RNG_SEED = 26
# Seed of the RNG used to optimize the ground pivot of HOLY_NUMBERS' reversal.
const HOLY_SEED = 1

# Starting shape and forward ground pivot. They were found by an earlier
# exploratory Metropolis search over the same shape space and are used here
# as given.
const CENTER_SHAPE = SVector(37.6116705029732, 56.84068177761135, 48.783970193833724, 57.623842435604004, 62.91205778773465, 42.83696709843785, 67.73839060965577, 49.46214859401927, 56.72382146519345, 80.77473397995396)
const CENTER_P_FWD = SVector(47.01912501406713, -7.438866670425258)
const M = HOLY_NUMBERS.m

const D = 10
const N_INIT = 70        # > 66 = 1 + D + D(D+1)/2 points needed for a quadratic fit
const INIT_RADIUS = 1.0  # std of the Gaussian ball sampled around CENTER_SHAPE
const N_ITER = 60        # longer runs were observed to drift to worse trade-offs
const MAX_TRIES = 2000

evaluate_full(shape) = evaluate_linkages(shape, CENTER_P_FWD, M)

function evaluate(shape::SVector{10,Float64})
    try
        result = evaluate_full(shape)
        result === nothing && return PENALTY
        return energy(result...)
    catch
        return PENALTY
    end
end

function print_pair(label, pf, pr, E)
    @printf("%s: E=%.4f f_fwd=%.4f f_rev=%.4f |Δh|=%.4f area=%.0f/%.0f lift=%.1f/%.1f leftcurv=%.1f/%.1f minx=%.1f/%.1f\n",
        label, E, pf.flatness, pr.flatness, abs(pf.height - pr.height), pf.area, pr.area,
        pf.lift, pr.lift, pf.left_curv, pr.left_curv, pf.min_x, pr.min_x)
end

function search_invertible()
    pf0, pr0 = evaluate_full(CENTER_SHAPE)
    E0 = energy(pf0, pr0)
    print_pair("center", pf0, pr0, E0)

    rng = MersenneTwister(RNG_SEED)
    ps_init = SVector{10,Float64}[]
    fs_init = Float64[]
    tries = 0
    while length(ps_init) < N_INIT
        tries += 1
        tries > MAX_TRIES && error("could not sample $N_INIT valid initial points within $MAX_TRIES tries")
        p = CENTER_SHAPE + INIT_RADIUS * SVector{10,Float64}(randn(rng, 10))
        f = evaluate(p)
        f >= PENALTY && continue
        push!(ps_init, p)
        push!(fs_init, f)
    end
    println("sampled $(length(ps_init)) initial points ($tries tries), best so far: ", minimum(fs_init))

    ps, fs = optimize_qfm(evaluate, ps_init, fs_init, N_ITER)
    i_best = argmin(fs)
    pf, pr = evaluate_full(ps[i_best])
    print_pair("qfm_best", pf, pr, fs[i_best])

    result = (;
        description = "QFM search of the link lengths b..k around `center`; see scripts/01_search.jl",
        rng_seed = RNG_SEED,
        eval_seed = EVAL_SEED,
        center = pair_summary(pf0, pr0; E=E0),
        qfm_best = pair_summary(pf, pr; E=fs[i_best]),
    )
    write_json(joinpath(RESULTS_DIR, "invertible_holy_numbers.json"), result)
end

function search_holy_numbers_reversal()
    linkage_fwd = HOLY_NUMBERS
    linkage_rev_raw = find_direction_reversal(linkage_fwd)
    linkage_rev = optimize_ground_point(linkage_rev_raw, THETA_WIDTH; rng=StableRNG(HOLY_SEED), delta=0.3)
    pf, pr = profile(linkage_fwd), profile(linkage_rev)
    print_pair("holy_numbers", pf, pr, energy(pf, pr))
    result = (;
        description = "HOLY_NUMBERS (forward, unchanged) and its reversal by moving only the ground pivot; see scripts/01_search.jl",
        rng_seed = HOLY_SEED,
        pair = pair_summary(pf, pr),
    )
    write_json(joinpath(RESULTS_DIR, "holy_numbers_reversal.json"), result)
end

function main()
    mkpath(RESULTS_DIR)
    search_holy_numbers_reversal()
    search_invertible()
    println("Results written to $RESULTS_DIR")
end

main()
