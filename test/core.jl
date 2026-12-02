@testset "Linkage" begin
    @testset "constructor and field access" begin
        linkage = Linkage(1.0, 2.0, 3.0, 4.0, 5.0, 6.0, 7.0, 8.0, 9.0, 10.0, 11.0, 12.0, 13.0)
        @test linkage.a == 1.0
        @test linkage.b == 2.0
        @test linkage.c == 3.0
        @test linkage.d == 4.0
        @test linkage.e == 5.0
        @test linkage.f == 6.0
        @test linkage.g == 7.0
        @test linkage.h == 8.0
        @test linkage.i == 9.0
        @test linkage.j == 10.0
        @test linkage.k == 11.0
        @test linkage.l == 12.0
        @test linkage.m == 13.0
    end

    @testset "SVector round-trip" begin
        linkage = HOLY_NUMBERS
        v = vec(linkage)
        linkage2 = Linkage(v)
        @test v == SVector{13,Float64}(38.0, 41.5, 39.3, 40.1, 55.8, 39.4, 36.7, 65.7, 49.0, 50.0, 61.9, -7.8, 15.0)
        for name in fieldnames(Linkage)
            @test getfield(linkage2, name) == getfield(linkage, name)
        end
    end

    @testset "SVector indexing matches field order" begin
        linkage = Linkage(1.0, 2.0, 3.0, 4.0, 5.0, 6.0, 7.0, 8.0, 9.0, 10.0, 11.0, 12.0, 13.0)
        v = vec(linkage)
        for (i, name) in enumerate(fieldnames(Linkage))
            @test v[i] == getfield(linkage, name)
        end
    end
end

@testset "set_P3" begin
    linkage = HOLY_NUMBERS
    linkage′ = set_P3(linkage, SVector(12.0, -34.0))

    @testset "a, l set to the given values" begin
        @test linkage′.a == 12.0
        @test linkage′.l == -34.0
    end

    @testset "other fields unchanged" begin
        for name in fieldnames(Linkage)
            name in (:a, :l) && continue
            @test getfield(linkage′, name) == getfield(linkage, name)
        end
    end
end

@testset "rotate_linkage" begin
    # Rotate a 2D point by θ using complex multiplication.
    rot(p, θ) = (z = Complex(p[1], p[2]) * cis(θ); SVector(real(z), imag(z)))

    linkage = HOLY_NUMBERS
    θ = deg2rad(37.0)
    linkage′ = rotate_linkage(linkage, θ)

    @testset "only a, l change" begin
        for name in fieldnames(Linkage)
            name in (:a, :l) && continue
            @test getfield(linkage′, name) == getfield(linkage, name)
        end
    end

    @testset "(a, l) rotated as a 2D point" begin
        @test SVector(linkage′.a, linkage′.l) ≈ rot(SVector(linkage.a, linkage.l), θ)
    end

    @testset "θ=0 is identity" begin
        linkage0 = rotate_linkage(linkage, 0.0)
        @test linkage0.a ≈ linkage.a
        @test linkage0.l ≈ linkage.l
    end

    @testset "composition: rotate(θ1) then rotate(θ2) == rotate(θ1+θ2)" begin
        θ1, θ2 = 0.7, 1.3
        lhs = rotate_linkage(rotate_linkage(linkage, θ1), θ2)
        rhs = rotate_linkage(linkage, θ1 + θ2)
        @test lhs.a ≈ rhs.a
        @test lhs.l ≈ rhs.l
    end

    @testset "whole-mechanism geometric consistency" begin
        # Rotating linkage by θ and shifting the crank angle by θ reproduces the
        # original mechanism's joints rotated by θ about the origin.
        φ = 0.8
        pos = LinkagePosition(linkage, φ)
        pos′ = LinkagePosition(linkage′, φ + θ)
        for name in fieldnames(LinkagePosition)
            @test getfield(pos′, name) ≈ rot(getfield(pos, name), θ) atol = 1e-9
        end
    end
end

@testset "HOLY_NUMBERS" begin
    @test HOLY_NUMBERS isa Linkage
    @test HOLY_NUMBERS.a == 38.0
    @test HOLY_NUMBERS.b == 41.5
    @test HOLY_NUMBERS.c == 39.3
    @test HOLY_NUMBERS.d == 40.1
    @test HOLY_NUMBERS.e == 55.8
    @test HOLY_NUMBERS.f == 39.4
    @test HOLY_NUMBERS.g == 36.7
    @test HOLY_NUMBERS.h == 65.7
    @test HOLY_NUMBERS.i == 49.0
    @test HOLY_NUMBERS.j == 50.0
    @test HOLY_NUMBERS.k == 61.9
    @test HOLY_NUMBERS.l == -7.8
    @test HOLY_NUMBERS.m == 15.0
end

@testset "cci" begin
    @testset "equilateral triangle" begin
        a = SVector{2,Float64}(0.0, 0.0)
        b = SVector{2,Float64}(1.0, 0.0)
        p = cci(a, b, 1.0, 1.0)
        @test p[1] ≈ 0.5
        @test p[2] ≈ sqrt(3)/2
    end

    @testset "equal radii, wider separation" begin
        a = SVector{2,Float64}(0.0, 0.0)
        b = SVector{2,Float64}(3.0, 0.0)
        p = cci(a, b, 2.0, 2.0)
        @test p[1] ≈ 1.5
        @test p[2] ≈ sqrt(1.75)
    end

    @testset "result lies on both circles" begin
        a = SVector{2,Float64}(1.0, 2.0)
        b = SVector{2,Float64}(4.0, 6.0)
        r, s = 3.5, 4.0
        p = cci(a, b, r, s)
        @test hypot(p[1] - a[1], p[2] - a[2]) ≈ r
        @test hypot(p[1] - b[1], p[2] - b[2]) ≈ s
    end
end

@testset "LinkagePosition" begin
    @testset "fixed points" begin
        pos = LinkagePosition(HOLY_NUMBERS, 0.0)
        @test pos.P1 == SVector{2,Float64}(0.0, 0.0)
        @test pos.P3 == SVector{2,Float64}(HOLY_NUMBERS.a, HOLY_NUMBERS.l)
    end

    @testset "crank tip at θ=0" begin
        pos = LinkagePosition(HOLY_NUMBERS, 0.0)
        @test pos.P2[1] ≈ HOLY_NUMBERS.m atol=1e-12
        @test pos.P2[2] ≈ 0.0 atol=1e-12
    end

    @testset "crank tip at θ=π/2" begin
        pos = LinkagePosition(HOLY_NUMBERS, π/2)
        @test pos.P2[1] ≈ 0.0 atol=1e-12
        @test pos.P2[2] ≈ HOLY_NUMBERS.m atol=1e-12
    end

    @testset "all link lengths consistent" begin
        pos = LinkagePosition(HOLY_NUMBERS, 1.23)
        linkage = HOLY_NUMBERS
        d(a, b) = hypot((a - b)...)
        @test d(pos.P1, pos.P2) ≈ linkage.m atol=1e-10
        @test d(pos.P2, pos.P4) ≈ linkage.j atol=1e-10
        @test d(pos.P3, pos.P4) ≈ linkage.b atol=1e-10
        @test d(pos.P3, pos.P5) ≈ linkage.c atol=1e-10
        @test d(pos.P2, pos.P5) ≈ linkage.k atol=1e-10
        @test d(pos.P4, pos.P6) ≈ linkage.e atol=1e-10
        @test d(pos.P3, pos.P6) ≈ linkage.d atol=1e-10
        @test d(pos.P6, pos.P7) ≈ linkage.f atol=1e-10
        @test d(pos.P5, pos.P7) ≈ linkage.g atol=1e-10
        @test d(pos.P7, pos.P8) ≈ linkage.h atol=1e-10
        @test d(pos.P5, pos.P8) ≈ linkage.i atol=1e-10
    end

    @testset "link lengths at multiple angles" begin
        linkage = HOLY_NUMBERS
        d(a, b) = hypot((a - b)...)
        for θ in range(0, 2π; length=13)
            pos = LinkagePosition(linkage, θ)
            @test d(pos.P1, pos.P2) ≈ linkage.m atol=1e-10
            @test d(pos.P7, pos.P8) ≈ linkage.h atol=1e-10
            @test d(pos.P5, pos.P8) ≈ linkage.i atol=1e-10
        end
    end
end

@testset "LinkageLocus" begin
    @testset "default length" begin
        locus = LinkageLocus(HOLY_NUMBERS)
        @test length(locus.points) == 90
    end

    @testset "custom n" begin
        locus = LinkageLocus(HOLY_NUMBERS; n=36)
        @test length(locus.points) == 36
    end

    @testset "points match P8 of LinkagePosition" begin
        n = 20
        locus = LinkageLocus(HOLY_NUMBERS; n=n)
        for i in 1:n
            pos = LinkagePosition(HOLY_NUMBERS, 2π * (i-1) / n)
            @test locus.points[i] ≈ pos.P8 atol=1e-12
        end
    end

    @testset "periodicity" begin
        pos_start = LinkagePosition(HOLY_NUMBERS, 0.0)
        pos_end = LinkagePosition(HOLY_NUMBERS, 2π)
        @test pos_start.P8 ≈ pos_end.P8 atol=1e-10
    end
end

@testset "BBox" begin
    @testset "from LinkagePosition" begin
        pos = LinkagePosition(HOLY_NUMBERS, 0.0)
        bb = BBox(pos)
        @test bb.xmin <= bb.xmax
        @test bb.ymin <= bb.ymax
        @test bb.xmin <= 0.0 <= bb.xmax
        @test bb.ymin <= 0.0 <= bb.ymax
    end

    @testset "from LinkageLocus contains all points" begin
        locus = LinkageLocus(HOLY_NUMBERS)
        bb = BBox(locus)
        for p in locus.points
            @test bb.xmin <= p[1] <= bb.xmax
            @test bb.ymin <= p[2] <= bb.ymax
        end
    end

    @testset "from Linkage encompasses locus bbox" begin
        bb = BBox(HOLY_NUMBERS)
        bbl = BBox(LinkageLocus(HOLY_NUMBERS))
        @test bb.xmin <= bbl.xmin
        @test bb.xmax >= bbl.xmax
        @test bb.ymin <= bbl.ymin
        @test bb.ymax >= bbl.ymax
    end
end
