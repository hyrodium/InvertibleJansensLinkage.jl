# Visualization of Strandbeest linkage using Luxor.jl

"""
    LinkageAppearance

Bundles a `Linkage` with a crank angle and a display color, so several
linkages can be drawn overlaid on one canvas (e.g. to compare configurations).
"""
struct LinkageAppearance
    linkage::Linkage
    angle::Float64
    color::RGB{N0f8}
end

"""
    MultipleLinkageAppearance

A collection of [`LinkageAppearance`](@ref)s drawn overlaid on one canvas,
e.g. to compare several crank phases or a forward/reverse pair of linkages.
"""
struct MultipleLinkageAppearance
    linkages::Vector{LinkageAppearance}
end

# Convert SVector{2} to Luxor.Point with y-axis flip and scaling
function _luxor_point(p::SVector{2,Float64}; unitlength::Real=5)
    Luxor.Point(unitlength * p[1], -unitlength * p[2])
end

# Linkage segments: pairs of joint indices defining the 11 bars
const _SEGMENT_PAIRS = [
    (:P1, :P2), (:P2, :P4), (:P3, :P4), (:P2, :P5), (:P3, :P5),
    (:P4, :P6), (:P3, :P6), (:P6, :P7), (:P5, :P7), (:P5, :P8), (:P7, :P8),
]

function _joint(pos::LinkagePosition, name::Symbol)
    getfield(pos, name)
end

function _joints(pos::LinkagePosition)
    (pos.P1, pos.P2, pos.P3, pos.P4, pos.P5, pos.P6, pos.P7, pos.P8)
end

# Internal: paint the canvas background. Called once per drawing.
function _draw_background()
    Luxor.background(Luxor.RGB(1.0, 1.0, 1.0))
end

"""
    _draw_linkage(pos, locus; unitlength=5, showlength=false, color=RGB(1.0, 0.0, 0.0))

Internal: draw the linkage and locus onto the current Luxor canvas.
Does not paint the background, so several calls can be layered (see `_draw_background`).
"""
function _draw_linkage(pos::LinkagePosition, locus::LinkageLocus;
                       unitlength::Real=5, showlength::Bool=false,
                       color::RGB=RGB(1.0, 0.0, 0.0))
    # Draw locus (foot trajectory) in `color`
    Luxor.sethue(color)
    pts = locus.points
    for i in 1:length(pts)-1
        Luxor.line(_luxor_point(pts[i]; unitlength), _luxor_point(pts[i+1]; unitlength), :stroke)
    end
    Luxor.line(_luxor_point(pts[end]; unitlength), _luxor_point(pts[1]; unitlength), :stroke)

    # Draw L-shaped guide from P1 (origin) to the fixed point P3 = (a, l):
    # a horizontal leg (length a) then a vertical leg (length l).
    corner = SVector(pos.P3[1], pos.P1[2])
    Luxor.sethue(color/2)
    Luxor.setdash("dash")
    Luxor.line(_luxor_point(pos.P1; unitlength), _luxor_point(corner; unitlength), :stroke)
    Luxor.line(_luxor_point(corner; unitlength), _luxor_point(pos.P3; unitlength), :stroke)
    Luxor.setdash("solid")
    if showlength
        Luxor.sethue("black")
        Luxor.fontsize(24)
        mid_a = (pos.P1 + corner) / 2
        mid_l = (corner + pos.P3) / 2
        Luxor.text(string(round(corner[1] - pos.P1[1]; digits=2)),
                   _luxor_point(mid_a; unitlength); halign=:center, valign=:center)
        Luxor.text(string(round(pos.P3[2] - corner[2]; digits=2)),
                   _luxor_point(mid_l; unitlength); halign=:center, valign=:center)
    end

    # Draw linkage bars
    Luxor.sethue(color/10)
    for (s, e) in _SEGMENT_PAIRS
        ps = _joint(pos, s)
        pe = _joint(pos, e)
        Luxor.line(_luxor_point(ps; unitlength), _luxor_point(pe; unitlength), :stroke)
    end
    # Draw joints
    Luxor.sethue(color/10)
    for q in _joints(pos)
        Luxor.circle(_luxor_point(q; unitlength), 5, :fill)
    end

    # Optionally show segment lengths
    if showlength
        Luxor.sethue("black")
        Luxor.fontsize(24)
        for (s, e) in _SEGMENT_PAIRS
            ps = _joint(pos, s)
            pe = _joint(pos, e)
            mid = (ps + pe) / 2
            len = hypot((pe - ps)...)
            Luxor.text(string(round(len; digits=2)),
                       _luxor_point(mid; unitlength); halign=:center, valign=:center)
        end
    end
end

# Compute the pixel size and origin offset needed to fit pos and locus.
function _drawing_bounds(pos::LinkagePosition, locus::LinkageLocus; unitlength::Real=5)
    bb = BBox(pos)
    bbl = BBox(locus)
    xmin = min(bb.xmin, bbl.xmin) - 5
    xmax = max(bb.xmax, bbl.xmax) + 5
    ymin = min(bb.ymin, bbl.ymin) - 5
    ymax = max(bb.ymax, bbl.ymax) + 5

    w = round(Int, unitlength * (xmax - xmin))
    h = round(Int, unitlength * (ymax - ymin))
    return w, h, xmin, ymax
end

"""
    draw(filename, pos::LinkagePosition, locus::LinkageLocus;
         unitlength=5, showlength=false)

Draw the linkage at a given position with foot trajectory and save to `filename`.
The bounding box is computed automatically.
"""
function draw(filename::AbstractString, pos::LinkagePosition, locus::LinkageLocus;
              unitlength::Real=5, showlength::Bool=false)
    w, h, xmin, ymax = _drawing_bounds(pos, locus; unitlength)
    Luxor.Drawing(w, h, filename)
    Luxor.origin(round(Int, -unitlength * xmin), round(Int, unitlength * ymax))

    _draw_background()
    _draw_linkage(pos, locus; unitlength, showlength)

    Luxor.finish()
    Luxor.preview()
end

"""
    draw(pos::LinkagePosition, locus::LinkageLocus;
         unitlength=5, showlength=false) -> Luxor.Drawing

Draw the linkage at a given position with foot trajectory as an in-memory
image, without writing a file. Returns a `Luxor.Drawing` that VS Code
(and Jupyter/Pluto) render inline in the plot pane.
"""
function draw(pos::LinkagePosition, locus::LinkageLocus;
              unitlength::Real=5, showlength::Bool=false)
    w, h, xmin, ymax = _drawing_bounds(pos, locus; unitlength)
    d = Luxor.Drawing(w, h, :png)
    Luxor.origin(round(Int, -unitlength * xmin), round(Int, unitlength * ymax))

    _draw_background()
    _draw_linkage(pos, locus; unitlength, showlength)

    Luxor.finish()
    return d
end

"""
    draw(filename, linkage::Linkage, θ::Real;
         n=90, unitlength=5, showlength=false)

Draw the linkage at crank angle `θ` with foot trajectory and save to `filename`.
"""
function draw(filename::AbstractString, linkage::Linkage, θ::Real;
              n::Int=90, unitlength::Real=5, showlength::Bool=false)
    pos = LinkagePosition(linkage, θ)
    locus = LinkageLocus(linkage; n)
    draw(filename, pos, locus; unitlength, showlength)
end

"""
    draw(linkage::Linkage, θ::Real=0.0;
         n=90, unitlength=5, showlength=false) -> Luxor.Drawing

Draw the linkage at crank angle `θ` with foot trajectory as an in-memory
image, without writing a file. Returns a `Luxor.Drawing` that VS Code
(and Jupyter/Pluto) render inline in the plot pane.
"""
function draw(linkage::Linkage, θ::Real=0.0;
              n::Int=90, unitlength::Real=5, showlength::Bool=false)
    pos = LinkagePosition(linkage, θ)
    locus = LinkageLocus(linkage; n)
    draw(pos, locus; unitlength, showlength)
end

# Automatically render a Linkage as a static image in plot panes
# (VS Code, Jupyter, Pluto) that request the image/png MIME type.
function Base.show(io::IO, mime::MIME"image/png", linkage::Linkage)
    show(io, mime, draw(linkage))
end

"""
    draw(filename, linkage::Linkage;
         n=90, unitlength=5, showlength=false)

Create an animated GIF of the linkage over one full crank rotation.
"""
function draw(filename::AbstractString, linkage::Linkage;
              n::Int=90, unitlength::Real=5, showlength::Bool=false)
    positions = [LinkagePosition(linkage, 2π * i / n) for i in 0:n-1]
    locus = LinkageLocus(linkage; n)

    bb = BBox(linkage; n)
    bbl = BBox(locus)
    xmin = min(bb.xmin, bbl.xmin) - 5
    xmax = max(bb.xmax, bbl.xmax) + 5
    ymin = min(bb.ymin, bbl.ymin) - 5
    ymax = max(bb.ymax, bbl.ymax) + 5

    w = round(Int, unitlength * (xmax - xmin))
    h = round(Int, unitlength * (ymax - ymin))

    function frame(scene, framenumber)
        Luxor.origin(round(Int, -unitlength * xmin), round(Int, unitlength * ymax))
        _draw_background()
        _draw_linkage(positions[framenumber], locus; unitlength, showlength)
    end

    movie = Luxor.Movie(w, h, "linkage_motion", 1:n)
    Luxor.animate(movie, [Luxor.Scene(movie, frame, 1:n)];
                  creategif=true, pathname=filename)
end

# Compute the pixel size and origin offset needed to fit several appearances,
# plus the LinkagePosition/LinkageLocus computed for each.
function _drawing_bounds(appearance::MultipleLinkageAppearance; unitlength::Real=5, n::Int=90)
    poss = LinkagePosition[]
    loci = LinkageLocus[]
    boxes = BBox[]
    for la in appearance.linkages
        pos = LinkagePosition(la.linkage, la.angle)
        locus = LinkageLocus(la.linkage; n)
        push!(poss, pos)
        push!(loci, locus)
        push!(boxes, BBox(pos))
        push!(boxes, BBox(locus))
    end
    xmin = minimum(b.xmin for b in boxes) - 5
    xmax = maximum(b.xmax for b in boxes) + 5
    ymin = minimum(b.ymin for b in boxes) - 5
    ymax = maximum(b.ymax for b in boxes) + 5

    w = round(Int, unitlength * (xmax - xmin))
    h = round(Int, unitlength * (ymax - ymin))
    return w, h, xmin, ymax, poss, loci
end

"""
    draw(filename, appearance::MultipleLinkageAppearance; n=90, unitlength=5, showlength=false)

Draw several linkages overlaid on one canvas, each at its own crank angle
and color (see [`LinkageAppearance`](@ref)), and save to `filename`.
Useful for comparing crank phases or a forward/reverse pair of linkages.
"""
function draw(filename::AbstractString, appearance::MultipleLinkageAppearance;
              n::Int=90, unitlength::Real=5, showlength::Bool=false)
    w, h, xmin, ymax, poss, loci = _drawing_bounds(appearance; unitlength, n)
    Luxor.Drawing(w, h, filename)
    Luxor.origin(round(Int, -unitlength * xmin), round(Int, unitlength * ymax))

    _draw_background()
    for (la, pos, locus) in zip(appearance.linkages, poss, loci)
        _draw_linkage(pos, locus; unitlength, showlength, color=la.color)
    end

    Luxor.finish()
    Luxor.preview()
end

"""
    draw(appearance::MultipleLinkageAppearance;
         n=90, unitlength=5, showlength=false) -> Luxor.Drawing

Draw several linkages overlaid on one canvas as an in-memory image, without
writing a file. Returns a `Luxor.Drawing` that VS Code (and Jupyter/Pluto)
render inline in the plot pane.
"""
function draw(appearance::MultipleLinkageAppearance;
              n::Int=90, unitlength::Real=5, showlength::Bool=false)
    w, h, xmin, ymax, poss, loci = _drawing_bounds(appearance; unitlength, n)
    d = Luxor.Drawing(w, h, :png)
    Luxor.origin(round(Int, -unitlength * xmin), round(Int, unitlength * ymax))

    _draw_background()
    for (la, pos, locus) in zip(appearance.linkages, poss, loci)
        _draw_linkage(pos, locus; unitlength, showlength, color=la.color)
    end

    Luxor.finish()
    return d
end

# Automatically render a MultipleLinkageAppearance as a static image in plot
# panes (VS Code, Jupyter, Pluto) that request the image/png MIME type.
function Base.show(io::IO, mime::MIME"image/png", appearance::MultipleLinkageAppearance)
    show(io, mime, draw(appearance))
end

"""
    draw(filename, appearance::LinkageAppearance; n=90, unitlength=5, showlength=false)

Draw a single linkage using the angle and color stored in `appearance`, and
save to `filename`.
"""
function draw(filename::AbstractString, appearance::LinkageAppearance;
              n::Int=90, unitlength::Real=5, showlength::Bool=false)
    draw(filename, MultipleLinkageAppearance([appearance]); n, unitlength, showlength)
end

"""
    draw(appearance::LinkageAppearance;
         n=90, unitlength=5, showlength=false) -> Luxor.Drawing

Draw a single linkage using the angle and color stored in `appearance` as an
in-memory image, without writing a file.
"""
function draw(appearance::LinkageAppearance;
              n::Int=90, unitlength::Real=5, showlength::Bool=false)
    draw(MultipleLinkageAppearance([appearance]); n, unitlength, showlength)
end

# Automatically render a LinkageAppearance as a static image in plot panes
# (VS Code, Jupyter, Pluto) that request the image/png MIME type.
function Base.show(io::IO, mime::MIME"image/png", appearance::LinkageAppearance)
    show(io, mime, draw(appearance))
end
