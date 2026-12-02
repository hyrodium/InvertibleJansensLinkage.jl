# Walking-direction reversal by moving only the ground pivot P3 = (a, l).

"""
    optimize_ground_point(linkage::Linkage, theta_width::Real;
                          rng::AbstractRNG=Random.default_rng(),
                          delta=0.3, n_init=10, n_iter=30, max_tries=1000,
                          n_restarts=5, shrink=0.5,
                          extra_penalty=Returns(0.0)) -> Linkage

Optimize the ground pivot `P3 = (a, l)` of `linkage` in 2D to minimize
[`metric_flatness`](@ref)`(linkage′, theta_width) + extra_penalty(linkage′)`,
searching in the neighborhood of the current `P3`. All link lengths
(`b`–`k`, `m`) are left untouched.

The search uses the Quadratic Fitting Method (`QuadraticOptimizer.optimize_qfm!`).
Candidates that are geometrically infeasible (two circles that do not intersect)
or that flip the rotation direction of the foot locus
(`sign(metric_area(LinkageLocus(linkage′)))`) are treated as invalid and never
passed to the quadratic fit, so the search stays within `linkage`'s own
walking-direction basin.

Algorithm:
1. Draw `n_init` valid starting points uniformly from the disc of radius
   `delta` around the current center (rejection sampling with at most
   `max_tries` draws). Random numbers come from `rng`.
2. Run QFM in place for up to `n_iter` steps; if a step proposes an invalid
   point, stop and keep the valid history collected so far.
3. Repeat `n_restarts` times, each time re-centering on the best point found so
   far and multiplying the radius by `shrink`. This helps when the input lies
   close to the reversal boundary, e.g. right after
   [`find_direction_reversal`](@ref).

An error is thrown only if the first restart finds no valid point at all.

`extra_penalty(linkage′)` can steer the search beyond pure flatness, e.g. a
term that penalizes deviation from a target ground height.

Pass an explicit `rng` (e.g. `StableRNG(seed)` from StableRNGs.jl) for
reproducible results.
"""
function optimize_ground_point(linkage::Linkage, theta_width::Real;
                               rng::AbstractRNG=Random.default_rng(),
                               delta::Real=0.3, n_init::Int=10, n_iter::Int=30,
                               max_tries::Int=1000, n_restarts::Int=5, shrink::Real=0.5,
                               extra_penalty=Returns(0.0))
    dir0 = sign(metric_area(LinkageLocus(linkage)))
    function energy(p)
        linkage′ = set_P3(linkage, p)
        sign(metric_area(LinkageLocus(linkage′))) == dir0 || throw(DomainError(p, "rotation direction changed"))
        return metric_flatness(linkage′, theta_width) + extra_penalty(linkage′)
    end

    center = SVector(linkage.a, linkage.l)
    best_p = center
    best_f = energy(center)
    d = delta

    for restart in 1:n_restarts
        ps = SVector{2,Float64}[]
        fs = Float64[]
        tries = 0
        while length(ps) < n_init
            tries += 1
            if tries > max_tries
                restart == 1 && isempty(ps) && error("could not find $n_init feasible ground points within delta=$delta of ($(linkage.a), $(linkage.l))")
                break
            end
            φ = 2π * rand(rng)
            r = d * sqrt(rand(rng))
            p = center + r * SVector(cos(φ), sin(φ))
            f = try
                energy(p)
            catch
                continue
            end
            push!(ps, p)
            push!(fs, f)
        end

        if !isempty(ps)
            try
                optimize_qfm!(energy, ps, fs, n_iter)
            catch
                # A QFM step left the valid region; keep the history collected so far.
            end

            i = argmin(fs)
            if fs[i] < best_f
                best_f = fs[i]
                best_p = ps[i]
            end
        end

        center = best_p
        d *= shrink
    end

    return set_P3(linkage, best_p)
end

"""
    find_direction_reversal(linkage::Linkage; r_factor=1.05, max_steps=200, n_bisect=40, margin=1.1) -> Linkage

Move the ground pivot `P3 = (a, l)` radially (keeping its direction from the
crank center `P1`) until the foot locus reverses its rotation direction, i.e.
until `sign(metric_area(LinkageLocus(linkage′)))` flips.

On each step the distance of `P3` from the origin is multiplied by `r_factor`
(outward for `r_factor > 1`, inward for `r_factor < 1`). Once a flip is
detected, the threshold radius is located by `n_bisect` bisection steps, and
the returned `Linkage` is placed `margin` times further past that threshold
(in the search direction), so that it lies safely inside the reversed basin.
That leaves room for a subsequent [`optimize_ground_point`](@ref) call.

Geometrically infeasible radii are never accepted as a reversal: if the
linkage becomes infeasible before the direction flips, or no flip is found
within `max_steps` steps, an error is thrown.

This function is deterministic.
"""
function find_direction_reversal(linkage::Linkage; r_factor::Real=1.05, max_steps::Int=200, n_bisect::Int=40, margin::Real=1.1)
    r0 = hypot(linkage.a, linkage.l)
    θ0 = atan(linkage.l, linkage.a)
    sign0 = sign(metric_area(LinkageLocus(linkage)))

    at_radius(r) = set_P3(linkage, SVector(r * cos(θ0), r * sin(θ0)))
    function direction_at(r)
        try
            sign(metric_area(LinkageLocus(at_radius(r))))
        catch
            missing  # geometrically infeasible at this radius
        end
    end

    r_prev = r0
    r = r0
    for _ in 1:max_steps
        r *= r_factor
        if direction_at(r) !== sign0
            lo, hi = r_prev, r
            for _ in 1:n_bisect
                mid = (lo + hi) / 2
                direction_at(mid) === sign0 ? (lo = mid) : (hi = mid)
            end
            direction_at(hi) === -sign0 || error(
                "became geometrically infeasible at radius ≈ $hi before a " *
                "direction reversal was found; try a smaller r_factor",
            )
            # Push past the threshold for optimization headroom, backing off
            # toward `hi` (known feasible) if that overshoots into infeasibility.
            r_target = r_factor > 1 ? hi * margin : hi / margin
            while ismissing(direction_at(r_target))
                r_target = (hi + r_target) / 2
            end
            return at_radius(r_target)
        end
        r_prev = r
    end
    error("No direction reversal found within $max_steps steps (r_factor=$r_factor)")
end

"""
    find_direction_forward(linkage::Linkage=INVERSE_HOLY_NUMBERS;
                           r_factor=0.95, max_steps=200, n_bisect=40, margin=1.1) -> Linkage

Same as [`find_direction_reversal`](@ref), but by default starts from
[`INVERSE_HOLY_NUMBERS`](@ref) and moves the ground pivot *inward*
(`r_factor < 1`) to obtain a linkage that walks in the same direction as
[`HOLY_NUMBERS`](@ref). (Moving outward from `INVERSE_HOLY_NUMBERS` runs into
geometric infeasibility before the direction flips.)
"""
function find_direction_forward(linkage::Linkage=INVERSE_HOLY_NUMBERS; r_factor::Real=0.95, max_steps::Int=200, n_bisect::Int=40, margin::Real=1.1)
    find_direction_reversal(linkage; r_factor, max_steps, n_bisect, margin)
end
