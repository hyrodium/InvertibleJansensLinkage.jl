# Test metric functions against synthetic loci with known analytical properties.
# Reference values computed via Gauss quadrature (FastGaussQuadrature) and
# automatic differentiation (ForwardDiff) on the continuous parametric curves.

# ── Reference computation helpers ─────────────────────────────────────

"""Gauss-Legendre quadrature of `f` over `[a, b]`."""
function _gauss_quad(f, a, b; n=100)
    nodes, weights = gausslegendre(n)
    mid = (a + b) / 2
    half = (b - a) / 2
    return half * sum(w * f(mid + half * x) for (x, w) in zip(nodes, weights))
end

"""Mean of `f` over `[a, b]` via Gauss quadrature."""
function _gauss_mean(f, a, b; n=100)
    return _gauss_quad(f, a, b; n=n) / (b - a)
end

"""Speed `|d/dθ (cx, cy)|` at `θ` via ForwardDiff."""
function _ref_speed(cx, cy, θ)
    dx = ForwardDiff.derivative(cx, θ)
    dy = ForwardDiff.derivative(cy, θ)
    return hypot(dx, dy)
end

"""Signed curvature `(x'y'' − y'x'') / |v|³` at `θ` via ForwardDiff."""
function _ref_curvature(cx, cy, θ)
    dx = ForwardDiff.derivative(cx, θ)
    dy = ForwardDiff.derivative(cy, θ)
    d2x = ForwardDiff.derivative(t -> ForwardDiff.derivative(cx, t), θ)
    d2y = ForwardDiff.derivative(t -> ForwardDiff.derivative(cy, t), θ)
    return (dx * d2y - dy * d2x) / hypot(dx, dy)^3
end

# ── Synthetic locus constructors ──────────────────────────────────────

"""CCW circle of radius `R` centered at (`cx`, `cy`)."""
function _circle_locus(R, n; cx=0.0, cy=0.0)
    pts = [SVector(cx + R * cos(2π * i / n), cy + R * sin(2π * i / n)) for i in 0:n-1]
    return LinkageLocus(pts)
end

"""
D-shape: upper semicircle (radius `W`) + flat bottom (y = 0).
Traced CW: θ ∈ [0,π) semicircle from (−W,0) via (0,W) to (W,0);
           θ ∈ [π,2π) flat line from (W,0) back to (−W,0).
Curve is continuous (no jumps at break points).
"""
function _dshape_locus(W, n)
    pts = Vector{SVector{2,Float64}}(undef, n)
    for i in 0:n-1
        θ = 2π * i / n
        if θ < π
            pts[i+1] = SVector(-W * cos(θ), W * sin(θ))
        else
            t = (θ - π) / π
            pts[i+1] = SVector(W * (1 - 2t), 0.0)
        end
    end
    return LinkageLocus(pts)
end

"""
Rectangle: upper line at y = `H`, lower line at y = 0, half-width `W`.
Traced CW: θ ∈ [0,π) upper line (−W,H)→(W,H);
           θ ∈ [π,2π) lower line (W,0)→(−W,0).
Curve has discontinuities at θ = 0 and θ = π (vertical edges).
"""
function _rect_locus(W, H, n)
    pts = Vector{SVector{2,Float64}}(undef, n)
    for i in 0:n-1
        θ = 2π * i / n
        if θ < π
            t = θ / π
            pts[i+1] = SVector(-W + 2W * t, H)
        else
            t = (θ - π) / π
            pts[i+1] = SVector(W - 2W * t, 0.0)
        end
    end
    return LinkageLocus(pts)
end

# ── Tests ─────────────────────────────────────────────────────────────

@testset "metric.jl" begin

    @testset "_trapz_mean" begin
        @test _trapz_mean(fill(5.0, 11)) ≈ 5.0
        @test _trapz_mean(collect(0.0:1.0:10.0)) ≈ 5.0
        @test _trapz_mean([0.0, 1.0]) ≈ 0.5
        # Quadratic x² on [0,1]: Gauss quadrature reference
        v = [x^2 for x in range(0, 1; length=1001)]
        ref = _gauss_mean(x -> x^2, 0.0, 1.0)
        @test _trapz_mean(v) ≈ ref atol = 1e-6
    end

    @testset "_locus_interp" begin
        locus = _circle_locus(5.0, 100)
        pts = locus.points
        for i in 0:99
            θ = 2π * i / 100
            p = _locus_interp(pts, θ)
            @test p ≈ pts[i+1] atol = 1e-10
        end
        θ_mid = π / 100
        p = _locus_interp(pts, θ_mid)
        @test p ≈ (pts[1] + pts[2]) / 2 atol = 1e-10
    end

    # ─────────────────── Circle ───────────────────
    @testset "Circle R=$R" for R in [1.0, 10.0]
        n = 3600
        locus = _circle_locus(R, n)

        # Continuous parametric curve
        curve_x(θ) = R * cos(θ)
        curve_y(θ) = R * sin(θ)

        @testset "metric_area" begin
            # Green's theorem: A = ½ ∮ (x dy/dθ − y dx/dθ) dθ
            f(θ) = curve_x(θ) * ForwardDiff.derivative(curve_y, θ) -
                    curve_y(θ) * ForwardDiff.derivative(curve_x, θ)
            ref = _gauss_quad(f, 0.0, 2π) / 2
            @test metric_area(locus) ≈ ref rtol = 1e-5
        end

        @testset "exterior_angles sum ≈ 2π (CCW)" begin
            α = exterior_angles(locus)
            @test sum(α) ≈ 2π rtol = 1e-10
        end

        @testset "speeds match ForwardDiff" begin
            spd = speeds(locus)
            refs = [_ref_speed(curve_x, curve_y, 2π * (i - 1) / n) for i in 1:n]
            @test all(isapprox.(spd, refs, rtol = 1e-4))
        end

        @testset "curvatures match ForwardDiff" begin
            κ = curvatures(locus)
            refs = [_ref_curvature(curve_x, curve_y, 2π * (i - 1) / n) for i in 1:n]
            @test all(isapprox.(κ, refs, rtol = 1e-3))
        end

        @testset "metric_locus_elastic_energy" begin
            # ∫ κ² |v| dθ
            f(θ) = _ref_curvature(curve_x, curve_y, θ)^2 *
                    _ref_speed(curve_x, curve_y, θ)
            ref = _gauss_quad(f, 0.0, 2π)
            @test metric_locus_elastic_energy(locus) ≈ ref rtol = 1e-4
        end

        @testset "metric_ground_speed_cv ≈ 0" begin
            @test metric_ground_speed_cv(locus) < 1e-10
        end

        @testset "metric_ground_angle_range ≈ π" begin
            @test metric_ground_angle_range(locus) ≈ π atol = 2π / n
        end

        @testset "bottom_indices ≈ n/2" begin
            idx = bottom_indices(locus)
            @test n ÷ 2 - 2 ≤ length(idx) ≤ n ÷ 2 + 2
        end

        @testset "metric_ground_potential > 0" begin
            @test metric_ground_potential(locus) > 0
        end

        @testset "metric_ground_rmse > 0 (curved bottom)" begin
            @test metric_ground_rmse(locus) > 0
        end

        @testset "crank_ground range brackets lowest point" begin
            t0 = metric_crank_ground_begin(locus)
            t1 = metric_crank_ground_end(locus)
            @test t0 < t1
            @test 0 < (t1 - t0) < 2π
            # Lowest point at θ = 3π/2 must lie inside [t0, t1]
            θ_min = 3π / 2
            if t0 < 0
                @test t0 + 2π ≤ θ_min
            else
                @test t0 ≤ θ_min ≤ t1
            end
        end

        @testset "metric_height on [0, π]" begin
            ref = _gauss_mean(curve_y, 0.0, π)
            @test metric_height(locus, 0.0, π) ≈ ref rtol = 1e-3
        end

        @testset "metric_flatness on [0, π]" begin
            mean_y = _gauss_mean(curve_y, 0.0, π)
            ref = _gauss_mean(θ -> (curve_y(θ) - mean_y)^2, 0.0, π)
            @test metric_flatness(locus, 0.0, π) ≈ ref rtol = 1e-3
        end

        @testset "metric_ground_speed_mean on [0, π]" begin
            ref = _gauss_mean(θ -> _ref_speed(curve_x, curve_y, θ), 0.0, π)
            @test metric_ground_speed_mean(locus, 0.0, π) ≈ ref rtol = 1e-3
        end

        @testset "metric_ground_speed_variance on [0, π]" begin
            mean_spd = _gauss_mean(θ -> _ref_speed(curve_x, curve_y, θ), 0.0, π)
            ref = _gauss_mean(θ -> (_ref_speed(curve_x, curve_y, θ) - mean_spd)^2, 0.0, π)
            @test metric_ground_speed_variance(locus, 0.0, π) ≈ ref atol = 1e-4
        end
    end

    # ─────────────────── D-shape ───────────────────
    @testset "D-shape W=$W" for W in [5.0, 10.0]
        n = 1000
        locus = _dshape_locus(W, n)

        # Piecewise parametric curve (continuous, break at θ = π)
        cx_semi(θ) = -W * cos(θ)
        cy_semi(θ) = W * sin(θ)
        cx_flat(θ) = W * (1 - 2(θ - π) / π)
        cy_flat(θ) = zero(θ)

        @testset "metric_area" begin
            # Green's theorem on each smooth piece (curve is continuous → no jump terms)
            f_semi(θ) = cx_semi(θ) * ForwardDiff.derivative(cy_semi, θ) -
                         cy_semi(θ) * ForwardDiff.derivative(cx_semi, θ)
            f_flat(θ) = cx_flat(θ) * ForwardDiff.derivative(cy_flat, θ) -
                         cy_flat(θ) * ForwardDiff.derivative(cx_flat, θ)
            ref = (_gauss_quad(f_semi, 0.0, π) + _gauss_quad(f_flat, π, 2π)) / 2
            @test metric_area(locus) ≈ ref rtol = 1e-3
        end

        @testset "exterior_angles sum ≈ −2π (CW)" begin
            α = exterior_angles(locus)
            @test sum(α) ≈ -2π rtol = 1e-6
        end

        @testset "ground phase covers flat section" begin
            t0 = metric_crank_ground_begin(locus)
            t1 = metric_crank_ground_end(locus)
            @test t0 < t1
            ground_range = t1 - t0
            # Flat section is π radians; expect at least 80% detected
            @test ground_range > 0.8π
            @test ground_range < 1.5π
        end

        # Metrics on flat section [π+0.2, 2π−0.2] (safely away from corners)
        flat_a = π + 0.2
        flat_b = 2π - 0.2

        @testset "metric_flatness on flat section" begin
            mean_y = _gauss_mean(cy_flat, flat_a, flat_b)
            ref = _gauss_mean(θ -> (cy_flat(θ) - mean_y)^2, flat_a, flat_b)
            @test metric_flatness(locus, flat_a, flat_b) ≈ ref atol = 1e-10
        end

        @testset "metric_height on flat section" begin
            ref = _gauss_mean(cy_flat, flat_a, flat_b)
            @test metric_height(locus, flat_a, flat_b) ≈ ref atol = 1e-10
        end

        @testset "metric_ground_speed_mean on flat section" begin
            ref = _gauss_mean(θ -> _ref_speed(cx_flat, cy_flat, θ), flat_a, flat_b)
            @test metric_ground_speed_mean(locus, flat_a, flat_b) ≈ ref rtol = 0.05
        end

        @testset "metric_ground_speed_variance on flat section" begin
            mean_spd = _gauss_mean(θ -> _ref_speed(cx_flat, cy_flat, θ), flat_a, flat_b)
            ref = _gauss_mean(θ -> (_ref_speed(cx_flat, cy_flat, θ) - mean_spd)^2, flat_a, flat_b)
            @test metric_ground_speed_variance(locus, flat_a, flat_b) ≈ ref atol = 1e-6
        end

        @testset "curvatures on semicircle match ForwardDiff" begin
            κ = curvatures(locus)
            # Test interior semicircle points (skip near corners at θ=0, π)
            for i in (n÷20):(n÷2 - n÷20)
                θ = 2π * (i - 1) / n
                ref = _ref_curvature(cx_semi, cy_semi, θ)
                @test κ[i] ≈ ref rtol = 0.05
            end
        end
    end

    # ─────────────────── Rectangle ───────────────────
    @testset "Rectangle W=$W H=$H" for (W, H) in [(10.0, 5.0), (5.0, 20.0)]
        n = 10000
        locus = _rect_locus(W, H, n)

        # Piecewise parametric curve (discontinuous at θ = 0, π)
        cx_up(θ) = -W + 2W * θ / π
        cy_up(θ) = H * one(θ)
        cx_lo(θ) = W - 2W * (θ - π) / π
        cy_lo(θ) = zero(θ)

        @testset "metric_area" begin
            # Green's theorem on smooth pieces + jump corrections
            f_up(θ) = cx_up(θ) * ForwardDiff.derivative(cy_up, θ) -
                       cy_up(θ) * ForwardDiff.derivative(cx_up, θ)
            f_lo(θ) = cx_lo(θ) * ForwardDiff.derivative(cy_lo, θ) -
                       cy_lo(θ) * ForwardDiff.derivative(cx_lo, θ)
            smooth = _gauss_quad(f_up, 0.0, π) + _gauss_quad(f_lo, π, 2π)
            # Jumps at discontinuities: θ=π (W,H)→(W,0) and θ=2π→0 (−W,0)→(−W,H)
            jumps = cx_up(π) * cy_lo(π) - cx_lo(π) * cy_up(π) +
                    cx_lo(2π) * cy_up(0.0) - cx_up(0.0) * cy_lo(2π)
            ref = (smooth + jumps) / 2
            @test metric_area(locus) ≈ ref rtol = 1e-3
        end

        @testset "ground phase = lower line (σ=0 case)" begin
            t0 = metric_crank_ground_begin(locus)
            t1 = metric_crank_ground_end(locus)
            Δ = 2π / n
            # Lower line: indices n/2+1 … n → θ ∈ [π, 2π·(n−1)/n]
            @test t0 ≈ π atol = 2Δ
            @test t1 ≈ 2π * (n - 1) / n atol = 2Δ
        end

        @testset "metric_ground_rmse ≈ 0 (flat bottom)" begin
            @test metric_ground_rmse(locus) < 1e-10
        end

        # Metrics on lower line [π+0.1, 2π−0.1]
        flat_a = π + 0.1
        flat_b = 2π - 0.1

        @testset "metric_flatness on lower line" begin
            mean_y = _gauss_mean(cy_lo, flat_a, flat_b)
            ref = _gauss_mean(θ -> (cy_lo(θ) - mean_y)^2, flat_a, flat_b)
            @test metric_flatness(locus, flat_a, flat_b) ≈ ref atol = 1e-10
        end

        @testset "metric_height on lower line" begin
            ref = _gauss_mean(cy_lo, flat_a, flat_b)
            @test metric_height(locus, flat_a, flat_b) ≈ ref atol = 1e-10
        end

        @testset "bottom_indices ≈ lower half" begin
            idx = bottom_indices(locus)
            # ±1 tolerance for floating-point boundary at θ = π
            @test n ÷ 2 - 1 ≤ length(idx) ≤ n ÷ 2
        end
    end

    @testset "find_minimum_y" begin
        for linkage in (HOLY_NUMBERS, INVERSE_HOLY_NUMBERS, INVERTIBLE_HOLY_NUMBERS_FORWARD, INVERTIBLE_HOLY_NUMBERS_REVERSE)
            p = find_minimum_y(linkage)
            @test p isa SVector{2,Float64}

            # Reference: minimum y over a dense sampling of the continuous P8 trajectory.
            y(θ) = LinkagePosition(linkage, θ).P8[2]
            n = 100_000
            θs = range(0, 2π, length=n + 1)[1:end-1]
            ys = y.(θs)
            ymin, i = findmin(ys)

            @test p[2] ≈ ymin atol = 1e-6
            # It should be a stationary point of the continuous curve, not just the
            # discrete minimum of `ys`.
            @test abs(ForwardDiff.derivative(y, θs[i])) < 1e-2
        end
    end

    @testset "find_minimum_y_interval" begin
        for linkage in (HOLY_NUMBERS, INVERSE_HOLY_NUMBERS, INVERTIBLE_HOLY_NUMBERS_FORWARD, INVERTIBLE_HOLY_NUMBERS_REVERSE)
            w = deg2rad(120)
            I = find_minimum_y_interval(linkage, w)

            @test I isa ClosedInterval{Float64}
            @test IntervalSets.width(I) ≈ w atol = 1e-9

            y(θ) = LinkagePosition(linkage, θ).P8[2]
            nodes, weights = gausslegendre(50)
            half = w / 2
            integral(t0) = half * sum(wt * y(t0 + half + half * x) for (x, wt) in zip(nodes, weights))

            t0 = leftendpoint(I)

            # Reference: dense grid search over t0 ∈ [0, 2π).
            n_grid = 2000
            t0s = range(0, 2π, length=n_grid + 1)[1:end-1]
            ref_min = minimum(integral.(t0s))

            @test integral(t0) ≈ ref_min atol = 1e-3
            # Stationary point: d/dt0 ∫_I y dθ ≈ 0.
            @test abs(ForwardDiff.derivative(integral, t0)) < 1e-6
        end
    end

    @testset "metric_flatness(linkage, theta_width)" begin
        for linkage in (HOLY_NUMBERS, INVERSE_HOLY_NUMBERS, INVERTIBLE_HOLY_NUMBERS_FORWARD, INVERTIBLE_HOLY_NUMBERS_REVERSE)
            theta_width = deg2rad(120)
            f = metric_flatness(linkage, theta_width)
            @test f >= 0

            # Reference: dense sampling of the same interval I, trapezoidal quadrature.
            I = find_minimum_y_interval(linkage, theta_width)
            t0 = leftendpoint(I)
            y(θ) = LinkagePosition(linkage, θ).P8[2]
            n = 100_000
            ys = [y(t0 + theta_width * i / n) for i in 0:n]
            y_mean_ref = _trapz_mean(ys)
            flatness_ref = theta_width * _trapz_mean((ys .- y_mean_ref) .^ 2)

            @test f ≈ flatness_ref atol = 1e-4
        end

        @testset "HOLY_NUMBERS is flatter than a naive linkage" begin
            theta_width = deg2rad(120)
            naive = Linkage(40.0, 40.0, 40.0, 40.0, 50.0, 40.0, 40.0, 60.0, 50.0, 50.0, 60.0, -10.0, 15.0)
            @test metric_flatness(HOLY_NUMBERS, theta_width) < metric_flatness(naive, theta_width)
        end
    end

end
