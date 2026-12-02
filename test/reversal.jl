only_P3_differs(l1::Linkage, l2::Linkage) =
    all(getfield(l1, name) == getfield(l2, name) for name in fieldnames(Linkage) if name ∉ (:a, :l))

direction(linkage::Linkage) = sign(metric_area(LinkageLocus(linkage)))

@testset "optimize_ground_point" begin
    theta_width = deg2rad(120)
    linkage0 = HOLY_NUMBERS
    f0 = metric_flatness(linkage0, theta_width)

    linkage_best = optimize_ground_point(linkage0, theta_width; rng=StableRNG(1), delta=0.3)

    @test linkage_best isa Linkage
    @test only_P3_differs(linkage_best, linkage0)
    @test metric_flatness(linkage_best, theta_width) < f0
    @test direction(linkage_best) == direction(linkage0)
    @test hypot(linkage_best.a - linkage0.a, linkage_best.l - linkage0.l) < 2.0

    @testset "reproducible with an explicit rng" begin
        linkage_again = optimize_ground_point(linkage0, theta_width; rng=StableRNG(1), delta=0.3)
        @test linkage_again == linkage_best
    end

    @testset "extra_penalty is honored" begin
        # Penalize any ground point other than the initial one heavily: the
        # search must then keep (a, l) unchanged.
        penalty(l) = 1e6 * hypot(l.a - linkage0.a, l.l - linkage0.l)
        linkage_pinned = optimize_ground_point(linkage0, theta_width; rng=StableRNG(1), extra_penalty=penalty)
        @test linkage_pinned == linkage0
    end
end

@testset "find_direction_reversal" begin
    theta_width = deg2rad(120)
    linkage0 = optimize_ground_point(HOLY_NUMBERS, theta_width; rng=StableRNG(1), delta=0.3)
    dir0 = direction(linkage0)

    linkage_rev = find_direction_reversal(linkage0)

    @test linkage_rev isa Linkage
    @test only_P3_differs(linkage_rev, linkage0)
    @test direction(linkage_rev) == -dir0

    @testset "ground point moved further from the origin, same direction" begin
        r0 = hypot(linkage0.a, linkage0.l)
        r_rev = hypot(linkage_rev.a, linkage_rev.l)
        @test r_rev > r0
        @test Complex(linkage_rev.a, linkage_rev.l) / Complex(linkage0.a, linkage0.l) ≈ r_rev / r0 atol = 1e-8
    end

    @testset "deterministic" begin
        @test find_direction_reversal(linkage0) == linkage_rev
    end

    @testset "reversed configuration can be re-optimized without flipping back" begin
        linkage_rev_opt = optimize_ground_point(linkage_rev, theta_width; rng=StableRNG(2), delta=0.3)
        @test direction(linkage_rev_opt) == -dir0
        @test metric_flatness(linkage_rev_opt, theta_width) < metric_flatness(linkage_rev, theta_width)
    end
end

@testset "find_direction_forward" begin
    linkage_fwd = find_direction_forward()
    @test only_P3_differs(linkage_fwd, INVERSE_HOLY_NUMBERS)
    @test direction(linkage_fwd) == direction(HOLY_NUMBERS)
    @test direction(INVERSE_HOLY_NUMBERS) == -direction(HOLY_NUMBERS)
    @test hypot(linkage_fwd.a, linkage_fwd.l) < hypot(INVERSE_HOLY_NUMBERS.a, INVERSE_HOLY_NUMBERS.l)
end

@testset "INVERTIBLE_HOLY_NUMBERS" begin
    fwd = INVERTIBLE_HOLY_NUMBERS_FORWARD
    rev = INVERTIBLE_HOLY_NUMBERS_REVERSE
    @test only_P3_differs(fwd, rev)
    @test (fwd.a, fwd.l) != (rev.a, rev.l)
    @test direction(fwd) == direction(HOLY_NUMBERS)
    @test direction(rev) == -direction(HOLY_NUMBERS)
    @test fwd.m == rev.m == HOLY_NUMBERS.m
end
