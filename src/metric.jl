# Objective function parts for linkage optimization.
# Each function computes a scalar or vector quantity from a LinkageLocus.
# These are combined into an energy function by the optimization layer.

"""
    metric_area(locus::LinkageLocus) -> Float64

Signed area enclosed by the locus (shoelace formula).
Positive for counter-clockwise, negative for clockwise.
"""
function metric_area(locus::LinkageLocus)
    pts = locus.points
    n = length(pts)
    s = 0.0
    for i in 1:n
        j = mod1(i + 1, n)
        s += pts[i][1] * pts[j][2] - pts[j][1] * pts[i][2]
    end
    return s / 2
end

"""
    exterior_angles(locus::LinkageLocus) -> Vector{Float64}

Signed exterior angle at each sample point, computed from consecutive
displacement vectors using the cross-product formula.
"""
function exterior_angles(locus::LinkageLocus)
    pts = locus.points
    n = length(pts)
    angles = Vector{Float64}(undef, n)
    for i in 1:n
        p1 = pts[mod1(i - 1, n)]
        p2 = pts[i]
        p3 = pts[mod1(i + 1, n)]
        ax, ay = p2[1] - p1[1], p2[2] - p1[2]
        bx, by = p3[1] - p2[1], p3[2] - p2[2]
        angles[i] = atan(ax * by - ay * bx, ax * bx + ay * by)
    end
    return angles
end

"""
    speeds(locus::LinkageLocus) -> Vector{Float64}

Speed at each sample point via centered finite differences.
Assumes uniform crank angle spacing over one full rotation (2π).
"""
function speeds(locus::LinkageLocus)
    pts = locus.points
    n = length(pts)
    Δt = 2π / n
    spd = Vector{Float64}(undef, n)
    for i in 1:n
        prev = pts[mod1(i - 1, n)]
        next = pts[mod1(i + 1, n)]
        spd[i] = norm(next - prev) / (2Δt)
    end
    return spd
end

"""
    curvatures(locus::LinkageLocus) -> Vector{Float64}

Curvature at each sample point: `exterior_angle / (Δt * speed)`.
"""
function curvatures(locus::LinkageLocus)
    pts = locus.points
    n = length(pts)
    Δt = 2π / n
    v = speeds(locus)
    α = exterior_angles(locus)
    return α ./ (Δt .* v)
end

"""
    _argextreme_coord(g::Function, linkage::Linkage; max_iter=50, tol=1e-12) -> Float64

Crank angle at which `g(LinkagePosition(linkage, θ).P8)` is smallest.
A coarse search over 12 crank angles picks a starting angle, then Newton's
method (derivatives via ForwardDiff) refines it to the nearest root of the
derivative. Same strategy as [`_argmin_y`](@ref), generalized to any scalar
function of the foot position (e.g. `p -> p[1]` for the leftmost point,
`p -> -p[2]` for the topmost).
"""
function _argextreme_coord(g::Function, linkage::Linkage; max_iter::Int=50, tol::Real=1e-12)
    f(θ) = g(LinkagePosition(linkage, θ).P8)
    df(θ) = ForwardDiff.derivative(f, θ)
    d2f(θ) = ForwardDiff.derivative(df, θ)

    n = 12
    θs = [2π * i / n for i in 0:n-1]
    θ = θs[argmin(f.(θs))]

    for _ in 1:max_iter
        Δθ = df(θ) / d2f(θ)
        θ -= Δθ
        abs(Δθ) < tol && break
    end

    return θ
end

"""
    _curvature_at(linkage::Linkage, θ::Real) -> Float64

Exact curvature of the foot (P8) trajectory at crank angle `θ`, computed
analytically from the first and second derivatives of the parametric curve
`θ -> LinkagePosition(linkage, θ).P8` (via ForwardDiff), not from a finite
difference over a sampled [`LinkageLocus`](@ref). This matters near a sharp
cusp: finite differences over a locus of ordinary resolution (e.g. the
default `n=90`) can *severely* underestimate curvature there (a cusp with
true curvature ~26 can read as ~8 at `n=90`), because the discrete stencil
averages across the fold instead of resolving it.
"""
function _curvature_at(linkage::Linkage, θ::Real)
    pos(t) = LinkagePosition(linkage, t).P8
    d1(t) = ForwardDiff.derivative(pos, t)
    d2(t) = ForwardDiff.derivative(d1, t)
    v = d1(θ)
    a = d2(θ)
    return abs(v[1] * a[2] - v[2] * a[1]) / (v[1]^2 + v[2]^2)^1.5
end

"""
    metric_apex_curvature(linkage::Linkage) -> Float64

Exact curvature of the foot (P8) trajectory at its highest point (largest
y), computed analytically (see [`_curvature_at`](@ref)) at the true
continuous extremum rather than the nearest sample of a discretized locus.
A large value means the coupler curve has a sharp cusp there -- the
linkage is passing very near a geometrically degenerate ("folded")
configuration at the top of the stroke, which concentrates mechanical
stress on the joints there. Lower is better.
"""
function metric_apex_curvature(linkage::Linkage)
    θ = _argextreme_coord(p -> -p[2], linkage)
    return _curvature_at(linkage, θ)
end

"""
    metric_left_curvature(linkage::Linkage) -> Float64

Exact curvature of the foot (P8) trajectory at its leftmost point
(smallest x), computed analytically (see [`_curvature_at`](@ref)) at the
true continuous extremum rather than the nearest sample of a discretized
locus. A large value means the coupler curve has a sharp cusp there -- the
linkage is passing very near a geometrically degenerate ("folded")
configuration, which concentrates mechanical stress on the joints there.
Lower is better.
"""
function metric_left_curvature(linkage::Linkage)
    θ = _argextreme_coord(p -> p[1], linkage)
    return _curvature_at(linkage, θ)
end

"""
    metric_boundary_curvature(linkage::Linkage, t_ground_begin::Real, t_ground_end::Real) -> Float64

Mean exact curvature of the foot trajectory at crank angles
`t_ground_begin` and `t_ground_end` (the start/end of a ground-contact
phase, e.g. from [`find_minimum_y_interval`](@ref)), computed analytically
(see [`_curvature_at`](@ref)) rather than snapped to the nearest sample of
a discretized locus. A large value means the foot's direction changes
sharply right as it touches or leaves the ground (a rough landing/liftoff);
a small value means a smooth transition.
"""
function metric_boundary_curvature(linkage::Linkage, t_ground_begin::Real, t_ground_end::Real)
    return (_curvature_at(linkage, t_ground_begin) + _curvature_at(linkage, t_ground_end)) / 2
end

"""
    metric_stride(linkage::Linkage, t_ground_begin::Real, t_ground_end::Real) -> Float64

Horizontal distance the foot (P8) travels between `t_ground_begin` and
`t_ground_end` -- the walking stride length contributed by this phase.
Larger is better.
"""
function metric_stride(linkage::Linkage, t_ground_begin::Real, t_ground_end::Real)
    x0 = LinkagePosition(linkage, t_ground_begin).P8[1]
    x1 = LinkagePosition(linkage, t_ground_end).P8[1]
    return abs(x1 - x0)
end

"""
    metric_lift_height(locus::LinkageLocus, ground_height::Real) -> Float64

How far the foot rises above `ground_height` (typically
[`metric_height`](@ref) of the ground-contact phase) over the whole cycle:
`maximum(y) - ground_height`. Larger is better (more swing clearance).
"""
function metric_lift_height(locus::LinkageLocus, ground_height::Real)
    return maximum(p[2] for p in locus.points) - ground_height
end

"""
    metric_locus_elastic_energy(locus::LinkageLocus) -> Float64

Elastic energy (bending energy) of the locus: ``∫ κ² ds``.
For a simple closed curve of perimeter ``L``, the minimum is ``4π²/L`` (attained by the circle).
Lower values indicate a smoother trajectory with more evenly distributed curvature.
"""
function metric_locus_elastic_energy(locus::LinkageLocus)
    κ = curvatures(locus)
    v = speeds(locus)
    n = length(κ)
    Δθ = 2π / n
    return sum(κ[i]^2 * v[i] for i in 1:n) * Δθ
end

"""
    metric_ground_potential(locus::LinkageLocus) -> Float64

Mean cube-root height above the lowest point.
Lower values indicate the foot spends more time near the ground.
"""
function metric_ground_potential(locus::LinkageLocus)
    pts = locus.points
    ymin = minimum(p[2] for p in pts)
    return sum(cbrt(p[2] - ymin) for p in pts) / length(pts)
end

"""
    bottom_indices(locus::LinkageLocus) -> Vector{Int}

Indices of locus points in the bottom half (below y-midpoint of BBox).
Defines the "ground contact phase" used by `metric_ground_rmse`, `metric_ground_angle_range`,
and `metric_ground_speed_cv`.
"""
function bottom_indices(locus::LinkageLocus)
    pts = locus.points
    bb = BBox(locus)
    ymid = (bb.ymin + bb.ymax) / 2
    return [i for i in 1:length(pts) if pts[i][2] < ymid]
end

"""
    metric_ground_speed_cv(locus::LinkageLocus) -> Float64

Coefficient of variation (std/mean) of foot speed during ground phase.
Lower values indicate more constant ground contact speed.
Returns `Inf` if fewer than 3 ground-phase points.
"""
function metric_ground_speed_cv(locus::LinkageLocus)
    idx = bottom_indices(locus)
    length(idx) < 3 && return Inf
    spd = speeds(locus)
    ground_spd = spd[idx]
    μ = sum(ground_spd) / length(ground_spd)
    μ ≈ 0 && return Inf
    σ = sqrt(sum((s - μ)^2 for s in ground_spd) / length(ground_spd))
    return σ / μ
end

"""
    metric_ground_rmse(locus::LinkageLocus) -> Float64

RMSE of y-coordinates from a least-squares line fitted to the ground phase
(points below the y-midpoint of the BBox). Lower values indicate a flatter ground path.
Returns `Inf` if no ground-phase points.
"""
function metric_ground_rmse(locus::LinkageLocus)
    pts = locus.points
    bottom_idx = bottom_indices(locus)
    isempty(bottom_idx) && return Inf

    xs = [pts[i][1] for i in bottom_idx]
    ys = [pts[i][2] for i in bottom_idx]
    nb = length(bottom_idx)
    mx, my = sum(xs) / nb, sum(ys) / nb
    sxx = sum((x - mx)^2 for x in xs)
    sxy = sum((xs[k] - mx) * (ys[k] - my) for k in 1:nb)
    β = sxx ≈ 0.0 ? 0.0 : sxy / sxx
    α = my - β * mx

    return sqrt(sum((ys[k] - (α + β * xs[k]))^2 for k in 1:nb) / nb)
end

"""
    metric_ground_angle_range(locus::LinkageLocus) -> Float64

Total crank angle (in radians) during which the foot is in the ground phase
(below the y-midpoint of the BBox). Larger values mean the foot stays on the
ground for a longer portion of the cycle.
"""
function metric_ground_angle_range(locus::LinkageLocus)
    n = length(locus.points)
    return length(bottom_indices(locus)) * (2π / n)
end

# Find the contiguous ground phase from the locus based on ±3σ of y in the
# bottom half.  Returns `(t_begin, t_end)` in radians with `t_begin < t_end`
# (negative angles when the phase wraps past 0).
function _ground_crank_range(locus::LinkageLocus)
    pts = locus.points
    n = length(pts)
    idx = bottom_indices(locus)
    length(idx) < 2 && return (NaN, NaN)

    ys = [pts[i][2] for i in idx]
    μ = sum(ys) / length(ys)
    σ = sqrt(sum((y - μ)^2 for y in ys) / length(ys))

    in_ground = [abs(pts[i][2] - μ) ≤ 3σ for i in 1:n]

    # Start from the lowest point and expand outward
    imin = argmin(p[2] for p in pts)

    begin_idx = imin
    for k in 1:n-1
        prev = mod1(imin - k, n)
        in_ground[prev] || break
        begin_idx = prev
    end

    end_idx = imin
    for k in 1:n-1
        nxt = mod1(imin + k, n)
        in_ground[nxt] || break
        end_idx = nxt
    end

    Δ = 2π / n
    t_begin = (begin_idx - 1) * Δ
    t_end = (end_idx - 1) * Δ
    if t_begin > t_end
        t_begin -= 2π
    end
    return (t_begin, t_end)
end

"""
    metric_crank_ground_begin(locus::LinkageLocus) -> Float64

Crank angle (radians) at which the ground phase begins.
The ground phase is the contiguous region around the lowest point
where y stays within ±3σ of the mean y of the bottom-half points.
May be negative when the phase wraps past crank angle 0.
"""
function metric_crank_ground_begin(locus::LinkageLocus)
    return _ground_crank_range(locus)[1]
end

"""
    metric_crank_ground_end(locus::LinkageLocus) -> Float64

Crank angle (radians) at which the ground phase ends.
See `metric_crank_ground_begin` for the definition of the ground phase.
"""
function metric_crank_ground_end(locus::LinkageLocus)
    return _ground_crank_range(locus)[2]
end

# Trapezoidal mean for equally-spaced samples (endpoints half-weighted).
# Approximates (1/L)∫f dt and converges as n→∞, giving n-invariance.
function _trapz_mean(v::AbstractVector)
    n = length(v) - 1
    return (v[1] / 2 + sum(@view(v[2:end-1])) + v[end] / 2) / n
end

"""
    metric_flatness(linkage::Linkage, t_ground_begin::Real, t_ground_end::Real; n=90) -> Float64

Variance of the foot (P8) y-coordinate over the crank angle range [t_ground_begin, t_ground_end].
Computed via trapezoidal quadrature so the result is invariant to the choice of `n`.
Lower values indicate a flatter foot path in the specified phase.
"""
function metric_flatness(linkage::Linkage, t_ground_begin::Real, t_ground_end::Real; n::Int=90)
    Δt = (t_ground_end - t_ground_begin) / n
    ys = [LinkagePosition(linkage, t_ground_begin + i * Δt).P8[2] for i in 0:n]
    ȳ = _trapz_mean(ys)
    return _trapz_mean((ys .- ȳ) .^ 2)
end

"""
    metric_flatness(linkage::Linkage, theta_width::Real; n_quad=50) -> Float64

Flatness of the foot (P8) trajectory over the width-`theta_width` interval
`I = find_minimum_y_interval(linkage, theta_width)` (the placement that minimizes
`∫_I y dθ`). Computed as `∫_I (y - y_mean)² dθ`, where
`y_mean = (1/theta_width) ∫_I y dθ` is the mean height over `I`.
Both integrals are evaluated by Gauss-Legendre quadrature (FastGaussQuadrature).
Lower values indicate a flatter foot path within `I`.
"""
function metric_flatness(linkage::Linkage, theta_width::Real; n_quad::Int=50)
    I = find_minimum_y_interval(linkage, theta_width; n_quad)
    t0 = leftendpoint(I)
    half = theta_width / 2

    y(θ) = LinkagePosition(linkage, θ).P8[2]
    nodes, weights = gausslegendre(n_quad)
    ys = y.(t0 .+ half .+ half .* nodes)

    y_mean = half * sum(weights .* ys) / theta_width
    return half * sum(weights .* (ys .- y_mean) .^ 2)
end

# Linearly interpolate the locus position at arbitrary crank angle t.
# The locus is assumed to sample one full period [0, 2π) uniformly.
function _locus_interp(pts::Vector{SVector{2,Float64}}, t::Real)
    np = length(pts)
    t = mod(t, 2π) / (2π) * np   # fractional 0-based index
    idx = floor(Int, t)
    frac = t - idx
    p1 = pts[mod(idx, np) + 1]
    p2 = pts[mod(idx + 1, np) + 1]
    return (1 - frac) * p1 + frac * p2
end

# Linearly interpolate the y-coordinate of the locus at arbitrary crank angle t.
# The locus is assumed to sample one full period [0, 2π) uniformly.
function _locus_interp_y(pts::Vector{SVector{2,Float64}}, t::Real)
    np = length(pts)
    t = mod(t, 2π) / (2π) * np   # fractional 0-based index
    idx = floor(Int, t)
    frac = t - idx
    y1 = pts[mod(idx, np) + 1][2]
    y2 = pts[mod(idx + 1, np) + 1][2]
    return (1 - frac) * y1 + frac * y2
end

"""
    metric_flatness(locus::LinkageLocus, t_ground_begin::Real, t_ground_end::Real; n=length(locus.points)) -> Float64

Variance of the foot y-coordinate over the crank angle range [t_ground_begin, t_ground_end].
Negative angles are supported (e.g. `metric_flatness(locus, -1, 1)`).
Interpolates between locus sample points and uses trapezoidal quadrature,
so the result is invariant to `n` and the locus resolution.
"""
function metric_flatness(locus::LinkageLocus, t_ground_begin::Real, t_ground_end::Real; n::Int=length(locus.points))
    pts = locus.points
    Δt = (t_ground_end - t_ground_begin) / n
    ys = [_locus_interp_y(pts, t_ground_begin + i * Δt) for i in 0:n]
    ȳ = _trapz_mean(ys)
    return _trapz_mean((ys .- ȳ) .^ 2)
end

"""
    metric_ground_speed_variance(linkage::Linkage, t_ground_begin::Real, t_ground_end::Real; n=90) -> Float64

Variance of the foot (P8) speed over the crank angle range [t_ground_begin, t_ground_end].
Lower values indicate more constant speed in the specified phase.
"""
function metric_ground_speed_variance(linkage::Linkage, t_ground_begin::Real, t_ground_end::Real; n::Int=90)
    Δt = (t_ground_end - t_ground_begin) / n
    positions = [LinkagePosition(linkage, t_ground_begin + i * Δt).P8 for i in 0:n]
    spds = Vector{Float64}(undef, n + 1)
    spds[1] = norm(positions[2] - positions[1]) / Δt
    for i in 2:n
        spds[i] = norm(positions[i+1] - positions[i-1]) / (2Δt)
    end
    spds[n+1] = norm(positions[n+1] - positions[n]) / Δt
    s̄ = _trapz_mean(spds)
    return _trapz_mean((spds .- s̄) .^ 2)
end

"""
    metric_ground_speed_variance(locus::LinkageLocus, t_ground_begin::Real, t_ground_end::Real; n=length(locus.points)) -> Float64

Variance of the foot speed over the crank angle range [t_ground_begin, t_ground_end].
Interpolates between locus sample points and uses trapezoidal quadrature,
so the result is invariant to `n` and the locus resolution.
"""
function metric_ground_speed_variance(locus::LinkageLocus, t_ground_begin::Real, t_ground_end::Real; n::Int=length(locus.points))
    pts = locus.points
    Δt = (t_ground_end - t_ground_begin) / n
    positions = [_locus_interp(pts, t_ground_begin + i * Δt) for i in 0:n]
    spds = Vector{Float64}(undef, n + 1)
    spds[1] = norm(positions[2] - positions[1]) / Δt
    for i in 2:n
        spds[i] = norm(positions[i+1] - positions[i-1]) / (2Δt)
    end
    spds[n+1] = norm(positions[n+1] - positions[n]) / Δt
    s̄ = _trapz_mean(spds)
    return _trapz_mean((spds .- s̄) .^ 2)
end

"""
    metric_ground_speed_mean(locus::LinkageLocus, t_ground_begin::Real, t_ground_end::Real; n=length(locus.points)) -> Float64

Mean foot speed over the crank angle range [t_ground_begin, t_ground_end].
Interpolates between locus sample points and uses trapezoidal quadrature,
so the result is invariant to `n` and the locus resolution.
"""
function metric_ground_speed_mean(locus::LinkageLocus, t_ground_begin::Real, t_ground_end::Real; n::Int=length(locus.points))
    pts = locus.points
    Δt = (t_ground_end - t_ground_begin) / n
    positions = [_locus_interp(pts, t_ground_begin + i * Δt) for i in 0:n]
    spds = Vector{Float64}(undef, n + 1)
    spds[1] = norm(positions[2] - positions[1]) / Δt
    for i in 2:n
        spds[i] = norm(positions[i+1] - positions[i-1]) / (2Δt)
    end
    spds[n+1] = norm(positions[n+1] - positions[n]) / Δt
    return _trapz_mean(spds)
end

"""
    metric_height(linkage::Linkage, t_ground_begin::Real, t_ground_end::Real; n=90) -> Float64

Mean y-coordinate of the foot (P8) over the crank angle range [t_ground_begin, t_ground_end].
Computed via trapezoidal quadrature so the result is invariant to the choice of `n`.
"""
function metric_height(linkage::Linkage, t_ground_begin::Real, t_ground_end::Real; n::Int=90)
    Δt = (t_ground_end - t_ground_begin) / n
    ys = [LinkagePosition(linkage, t_ground_begin + i * Δt).P8[2] for i in 0:n]
    return _trapz_mean(ys)
end

"""
    metric_height(locus::LinkageLocus, t_ground_begin::Real, t_ground_end::Real; n=length(locus.points)) -> Float64

Mean y-coordinate of the foot over the crank angle range [t_ground_begin, t_ground_end].
Interpolates between locus sample points and uses trapezoidal quadrature,
so the result is invariant to `n` and the locus resolution.
"""
function metric_height(locus::LinkageLocus, t_ground_begin::Real, t_ground_end::Real; n::Int=length(locus.points))
    pts = locus.points
    Δt = (t_ground_end - t_ground_begin) / n
    ys = [_locus_interp_y(pts, t_ground_begin + i * Δt) for i in 0:n]
    return _trapz_mean(ys)
end

"""
    _argmin_y(linkage::Linkage; max_iter=50, tol=1e-12) -> Float64

Crank angle at which the foot (P8) y-coordinate is smallest.
A coarse search over 12 crank angles (30° spacing) picks a starting angle,
then Newton's method (derivatives via ForwardDiff) refines it to the
nearest root of `dy/dθ`, where `y(θ) = LinkagePosition(linkage, θ).P8[2]`.
"""
function _argmin_y(linkage::Linkage; max_iter::Int=50, tol::Real=1e-12)
    y(θ) = LinkagePosition(linkage, θ).P8[2]
    dy(θ) = ForwardDiff.derivative(y, θ)
    d2y(θ) = ForwardDiff.derivative(dy, θ)

    n = 12
    θs = [2π * i / n for i in 0:n-1]
    θ = θs[argmin(y.(θs))]

    for _ in 1:max_iter
        Δθ = dy(θ) / d2y(θ)
        θ -= Δθ
        abs(Δθ) < tol && break
    end

    return θ
end

"""
    find_minimum_y(linkage::Linkage; max_iter=50, tol=1e-12) -> SVector{2,Float64}

Find the point on the foot (P8) trajectory with the smallest y-coordinate.
See [`_argmin_y`](@ref) for the search strategy.
"""
function find_minimum_y(linkage::Linkage; max_iter::Int=50, tol::Real=1e-12)
    θ = _argmin_y(linkage; max_iter, tol)
    return LinkagePosition(linkage, θ).P8
end

"""
    find_minimum_y_interval(linkage::Linkage, theta_width::Real; n_quad=50, max_iter=50, tol=1e-12) -> ClosedInterval{Float64}

Find the closed interval `I = [t0, t0+theta_width]` of crank angle (radians)
that minimizes `∫_I y(θ) dθ`, where `y(θ) = LinkagePosition(linkage, θ).P8[2]`.

The initial `t0` is centered on [`_argmin_y`](@ref)`(linkage)` (the same angle
`find_minimum_y` converges to), i.e. `t0 = _argmin_y(linkage) - theta_width/2`.
Newton's method then refines `t0` to a root of `d/dt0 ∫_I y dθ`, where the
integral is evaluated by Gauss-Legendre quadrature (FastGaussQuadrature) and
differentiated via ForwardDiff.
"""
function find_minimum_y_interval(linkage::Linkage, theta_width::Real; n_quad::Int=50, max_iter::Int=50, tol::Real=1e-12)
    y(θ) = LinkagePosition(linkage, θ).P8[2]
    nodes, weights = gausslegendre(n_quad)
    half = theta_width / 2
    I(t0) = half * sum(w * y(t0 + half + half * x) for (x, w) in zip(nodes, weights))
    dI(t0) = ForwardDiff.derivative(I, t0)
    d2I(t0) = ForwardDiff.derivative(dI, t0)

    t0 = _argmin_y(linkage) - half

    for _ in 1:max_iter
        Δt0 = dI(t0) / d2I(t0)
        t0 -= Δt0
        abs(Δt0) < tol && break
    end

    return t0..(t0 + theta_width)
end

