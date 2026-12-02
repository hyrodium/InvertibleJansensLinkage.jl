"""
    Linkage(a, b, c, d, e, f, g, h, i, j, k, l, m)
    Linkage(v::SVector{13,Float64})

Dimensions of a Jansen linkage, using Theo Jansen's 13 parameters `a`–`m`.

`a` and `l` are *not* link lengths: they are the x and y coordinates of the
ground pivot `P3` relative to the crank center `P1 = (0, 0)`. `b`–`k` are link
lengths and `m` is the crank length.

Topology (`P1` and `P3` are fixed):

```
P1 —m— P2            (crank)
P2 —j— P4,  P3 —b— P4
P3 —c— P5,  P2 —k— P5
P4 —e— P6,  P3 —d— P6
P6 —f— P7,  P5 —g— P7
P7 —h— P8,  P5 —i— P8  (P8 = foot)
```

`vec(linkage)` converts back to an `SVector{13,Float64}`.
"""
struct Linkage
    a::Float64  # x-offset of fixed point P3
    b::Float64  # P3 — P4
    c::Float64  # P3 — P5
    d::Float64  # P3 — P6
    e::Float64  # P4 — P6
    f::Float64  # P6 — P7
    g::Float64  # P5 — P7
    h::Float64  # P7 — P8
    i::Float64  # P5 — P8
    j::Float64  # P2 — P4
    k::Float64  # P2 — P5
    l::Float64  # y-offset of fixed point P3
    m::Float64  # P1 — P2 (crank)
end

"""
    LinkagePosition(linkage::Linkage, θ::Real)

Positions of the 8 joints `P1`–`P8` of `linkage` at crank angle `θ` (radians).
`P1` is the crank center (origin), `P3 = (a, l)` is the ground pivot and `P8` is
the foot. Each of `P4`–`P8` is obtained with [`cci`](@ref).

The element type `T` follows `θ`, so `θ` may be a `ForwardDiff.Dual`.
"""
struct LinkagePosition{T<:Real}
    P1::SVector{2,T}  # fixed crank center (origin)
    P2::SVector{2,T}  # crank tip
    P3::SVector{2,T}  # fixed ground point (a, l)
    P4::SVector{2,T}  # cci(P2, P3, j, b)
    P5::SVector{2,T}  # cci(P3, P2, c, k)
    P6::SVector{2,T}  # cci(P4, P3, e, d)
    P7::SVector{2,T}  # cci(P6, P5, f, g)
    P8::SVector{2,T}  # cci(P7, P5, h, i) — foot
end

function Linkage(v::SVector{13,Float64})
    Linkage(v[1], v[2], v[3], v[4], v[5], v[6], v[7], v[8], v[9], v[10], v[11], v[12], v[13])
end

function Base.vec(linkage::Linkage)
    SVector{13,Float64}(linkage.a, linkage.b, linkage.c, linkage.d, linkage.e, linkage.f, linkage.g, linkage.h, linkage.i, linkage.j, linkage.k, linkage.l, linkage.m)
end

"""
    set_P3(linkage::Linkage, p::SVector{2}) -> Linkage

Return `linkage` with its fixed ground point `P3` replaced by `p = (a, l)`. All other
parameters (`b`–`k`, `m`, i.e. link lengths and crank length) are unchanged.

This is the one degree of freedom a real Strandbeest-style machine could
plausibly actuate independently of the (shared) crank drive — e.g. per-leg
steering by moving each leg-group's ground point.
"""
function set_P3(linkage::Linkage, p::SVector{2})
    return Linkage(p[1], linkage.b, linkage.c, linkage.d, linkage.e, linkage.f, linkage.g, linkage.h, linkage.i, linkage.j, linkage.k, p[2], linkage.m)
end

function get_P3(linkage::Linkage)
    return SVector(linkage.a, linkage.l)
end

"""
    rotate_linkage(linkage::Linkage, θ::Real) -> Linkage

Rotate the whole linkage mechanism about the origin (P1) by angle `θ` (radians).
Only the fixed ground point `P3 = (a, l)` carries positional information; the
remaining parameters (`b`–`k`, `m`) are link lengths and are unaffected by rotation.
"""
function rotate_linkage(linkage::Linkage, θ::Real)
    a′ = linkage.a * cos(θ) - linkage.l * sin(θ)
    l′ = linkage.a * sin(θ) + linkage.l * cos(θ)
    return set_P3(linkage, SVector(a′, l′))
end

"""
    cci(a, b, r, s) -> SVector{2,Float64}

Circle-circle intersection.
Returns one intersection point of circle centered at `a` with radius `r`
and circle centered at `b` with radius `s`.
"""
function cci(a::SVector{2}, b::SVector{2}, r::Real, s::Real)
    d = b - a
    L = hypot(d[1], d[2])
    m = (r + s) / L
    n = (r - s) / L
    # Affine transform components
    cosα = m * n
    sinα = sqrt((m^2 - 1) * (1 - n^2))
    mid = (a + b) / 2
    half = d / 2
    x = mid[1] + cosα * half[1] - sinα * half[2]
    y = mid[2] + sinα * half[1] + cosα * half[2]
    return SVector{2}(x,y)
end

"""
    LinkageLocus(points::Vector{SVector{2,Float64}})
    LinkageLocus(linkage::Linkage; n=90)

A closed trajectory sampled at equally spaced crank angles, usually the foot
`P8` over one full crank rotation.
"""
struct LinkageLocus
    points::Vector{SVector{2,Float64}}
end

"""
    BBox(xmin, xmax, ymin, ymax)
    BBox(pos::LinkagePosition)
    BBox(locus::LinkageLocus)
    BBox(linkage::Linkage; n=90)

Axis-aligned bounding box.
"""
struct BBox
    xmin::Float64
    xmax::Float64
    ymin::Float64
    ymax::Float64
end

function LinkagePosition(linkage::Linkage, θ::Real)
    T = promote_type(typeof(θ), Float64)
    P1 = SVector{2,T}(0, 0)
    P2 = SVector{2,T}(linkage.m * cos(θ), linkage.m * sin(θ))
    P3 = SVector{2,T}(linkage.a, linkage.l)
    P4 = cci(P2, P3, linkage.j, linkage.b)
    P5 = cci(P3, P2, linkage.c, linkage.k)
    P6 = cci(P4, P3, linkage.e, linkage.d)
    P7 = cci(P6, P5, linkage.f, linkage.g)
    P8 = cci(P7, P5, linkage.h, linkage.i)
    return LinkagePosition(P1, P2, P3, P4, P5, P6, P7, P8)
end

# Foot trajectory (P8) over one full crank rotation.
function LinkageLocus(linkage::Linkage; n::Int=90)
    points = [LinkagePosition(linkage, 2π * i / n).P8 for i in 0:n-1]
    return LinkageLocus(points)
end

"""
    BBox(pos::LinkagePosition)

Bounding box of all joints at a single position.
"""
function BBox(pos::LinkagePosition)
    xs = SVector{8}(pos.P1[1], pos.P2[1], pos.P3[1], pos.P4[1], pos.P5[1], pos.P6[1], pos.P7[1], pos.P8[1])
    ys = SVector{8}(pos.P1[2], pos.P2[2], pos.P3[2], pos.P4[2], pos.P5[2], pos.P6[2], pos.P7[2], pos.P8[2])
    return BBox(minimum(xs), maximum(xs), minimum(ys), maximum(ys))
end

"""
    BBox(locus::LinkageLocus)

Bounding box of a foot trajectory.
"""
function BBox(locus::LinkageLocus)
    xs = [p[1] for p in locus.points]
    ys = [p[2] for p in locus.points]
    return BBox(minimum(xs), maximum(xs), minimum(ys), maximum(ys))
end

"""
    BBox(linkage::Linkage; n=90)

Bounding box of all joints over one full crank rotation.
"""
function BBox(linkage::Linkage; n::Int=90)
    positions = [LinkagePosition(linkage, 2π * i / n) for i in 0:n-1]
    boxes = BBox.(positions)
    return BBox(minimum(b.xmin for b in boxes), maximum(b.xmax for b in boxes),
                minimum(b.ymin for b in boxes), maximum(b.ymax for b in boxes))
end
