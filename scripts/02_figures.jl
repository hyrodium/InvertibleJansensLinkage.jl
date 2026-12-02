# Figures from the results of 01_search.jl (no search is re-run here).
#
# Usage (from the repository root):
#     julia --project=scripts scripts/02_figures.jl
#
# Writes to scripts/figures/:
#     invertible_holy_numbers.{png,svg}       forward (red) / reverse (blue) pair
#     invertible_holy_numbers_hexapod.gif     both sides of a 6-leg machine
#     holy_numbers_reversal.{png,svg}         same, for HOLY_NUMBERS
#     holy_numbers_hexapod.gif

include(joinpath(@__DIR__, "common.jl"))
using Luxor
using Colors
using ColorVectorSpace
using FixedPointNumbers: N0f8

const COLOR_FWD = RGB(1.0, 0.0, 0.0)
const COLOR_REV = RGB(0.2, 0.4, 1.0)

# ------------------------------------------------------------------
# Static overlay of a forward/reverse pair, each at the middle of its
# ground-contact phase.
# ------------------------------------------------------------------
function draw_pair(basename, linkage_fwd, linkage_rev)
    θ_mid(l) = (I = find_minimum_y_interval(l, THETA_WIDTH); (leftendpoint(I) + rightendpoint(I)) / 2)
    appearance = MultipleLinkageAppearance([
        LinkageAppearance(linkage_fwd, θ_mid(linkage_fwd), RGB{N0f8}(COLOR_FWD)),
        LinkageAppearance(linkage_rev, θ_mid(linkage_rev), RGB{N0f8}(COLOR_REV)),
    ])
    for ext in ("png", "svg")
        draw(joinpath(FIGURES_DIR, "$basename.$ext"), appearance)
    end
end

# ------------------------------------------------------------------
# Animated GIF of a 6-leg machine seen from the front: 3 legs per side, cranks
# 120° apart, the left side mirrored. Forward linkages are drawn in red,
# reverse linkages in blue; only the forward crank is drawn (it is shared).
# ------------------------------------------------------------------
const N_FRAMES = 90
const UNITLENGTH = 4.0
const PHASES = (0.0, 2π / 3, 4π / 3)

# Mirroring x reverses the apparent sense of rotation, so the mirrored side
# uses the negated angle; the extra -π makes both sides share the same 3
# screen angles of the crank arms.
mirror_angle(mirror::Int, θ::Real) = mirror == 1 ? θ : -θ - π

const NON_CRANK_PAIRS = [
    (:P2, :P4), (:P3, :P4), (:P2, :P5), (:P3, :P5),
    (:P4, :P6), (:P3, :P6), (:P6, :P7), (:P5, :P7), (:P5, :P8), (:P7, :P8),
]
const NON_CRANK_JOINTS = (:P3, :P4, :P5, :P6, :P7, :P8)

to_pt(p::SVector{2,Float64}, mirror::Int) = Luxor.Point(UNITLENGTH * mirror * p[1], -UNITLENGTH * p[2])

function draw_mechanism!(linkage::Linkage, θ::Real, mirror::Int, color)
    pos = LinkagePosition(linkage, mirror_angle(mirror, θ))
    Luxor.sethue(color)
    for (s, e) in NON_CRANK_PAIRS
        Luxor.line(to_pt(getfield(pos, s), mirror), to_pt(getfield(pos, e), mirror), :stroke)
    end
    for name in NON_CRANK_JOINTS
        Luxor.circle(to_pt(getfield(pos, name), mirror), 3, :fill)
    end
end

function draw_crank!(linkage::Linkage, θ::Real, mirror::Int)
    pos = LinkagePosition(linkage, mirror_angle(mirror, θ))
    Luxor.sethue("black")
    Luxor.line(to_pt(pos.P1, mirror), to_pt(pos.P2, mirror), :stroke)
    Luxor.circle(to_pt(pos.P1, mirror), 4, :fill)
    Luxor.circle(to_pt(pos.P2, mirror), 4, :fill)
end

function draw_locus!(locus::LinkageLocus, mirror::Int, color)
    Luxor.sethue(color)
    pts = locus.points
    n = length(pts)
    for i in 1:n
        Luxor.line(to_pt(pts[i], mirror), to_pt(pts[mod1(i + 1, n)], mirror), :stroke)
    end
end

function draw_hexapod_gif(path, linkage_fwd, linkage_rev)
    locus_fwd = LinkageLocus(linkage_fwd; n=N_FRAMES)
    locus_rev = LinkageLocus(linkage_rev; n=N_FRAMES)
    boxes = (BBox(linkage_fwd; n=N_FRAMES), BBox(linkage_rev; n=N_FRAMES), BBox(locus_fwd), BBox(locus_rev))
    leg_xmax = maximum(max(abs(b.xmin), abs(b.xmax)) for b in boxes)
    xmin, xmax = -leg_xmax - 5, leg_xmax + 5
    ymin = minimum(b.ymin for b in boxes) - 5
    ymax = maximum(b.ymax for b in boxes) + 5
    w = round(Int, UNITLENGTH * (xmax - xmin))
    h = round(Int, UNITLENGTH * (ymax - ymin))

    function frame(scene, framenumber)
        # The three cranks are 120° apart, so one third of a turn loops seamlessly.
        θ = 2π * (framenumber - 1) / N_FRAMES / 3
        Luxor.origin(round(Int, -UNITLENGTH * xmin), round(Int, UNITLENGTH * ymax))
        Luxor.background("white")
        for mirror in (1, -1)
            draw_locus!(locus_fwd, mirror, COLOR_FWD)
            draw_locus!(locus_rev, mirror, COLOR_REV)
            for phase in PHASES
                draw_mechanism!(linkage_fwd, θ + phase, mirror, COLOR_FWD / 2)
                draw_mechanism!(linkage_rev, θ + phase, mirror, COLOR_REV / 2)
                draw_crank!(linkage_fwd, θ + phase, mirror)
            end
        end
    end

    movie = Luxor.Movie(w, h, "hexapod", 1:N_FRAMES)
    Luxor.animate(movie, [Luxor.Scene(movie, frame, 1:N_FRAMES)]; creategif=true, pathname=path)
end

function main()
    mkpath(FIGURES_DIR)

    invertible = JSON.parsefile(joinpath(RESULTS_DIR, "invertible_holy_numbers.json"))["qfm_best"]
    holy = JSON.parsefile(joinpath(RESULTS_DIR, "holy_numbers_reversal.json"))["pair"]

    for (name, d) in (("invertible_holy_numbers", invertible), ("holy_numbers", holy))
        linkage_fwd = linkage_from_dict(d["linkage_forward"])
        linkage_rev = linkage_from_dict(d["linkage_reverse"])
        draw_pair(name == "holy_numbers" ? "holy_numbers_reversal" : name, linkage_fwd, linkage_rev)
        draw_hexapod_gif(joinpath(FIGURES_DIR, "$(name)_hexapod.gif"), linkage_fwd, linkage_rev)
    end
    println("Figures written to $FIGURES_DIR")
end

main()
