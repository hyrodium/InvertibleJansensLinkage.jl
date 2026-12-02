# InvertibleJansensLinkage.jl

[![Build Status](https://github.com/hyrodium/InvertibleJansensLinkage.jl/actions/workflows/CI.yml/badge.svg?branch=main)](https://github.com/hyrodium/InvertibleJansensLinkage.jl/actions/workflows/CI.yml?query=branch%3Amain)
[![Aqua QA](https://raw.githubusercontent.com/JuliaTesting/Aqua.jl/master/badge.svg)](https://github.com/JuliaTesting/Aqua.jl)

**Invertible**: the same linkage walks both forward and backward, switched by moving a single ground pivot.

![Invertible Jansen's linkage, forward (red) and reverse (blue)](scripts/figures/invertible_holy_numbers_hexapod.gif)

## Overview

[Theo Jansen](https://www.strandbeest.com/)'s linkage is described by 13
parameters `a`–`m`, the "holy numbers". `a` and `l` locate the ground pivot
`P3` relative to the crank center `P1`; the others are link lengths.

This package searches for a set of link lengths `b`–`k` that walks well in
**both** directions, where the only difference between the forward and the
reverse configuration is the ground pivot `P3 = (a, l)`. The result is shipped
as two constants:

- `INVERTIBLE_HOLY_NUMBERS_FORWARD`
- `INVERTIBLE_HOLY_NUMBERS_REVERSE`

The package also provides the deterministic tools that the search is built on:
the linkage kinematics, metrics of the foot locus, the direction-reversal
operations and drawing with [Luxor.jl](https://github.com/JuliaGraphics/Luxor.jl).
The search itself (objective weights and the optimization loop) lives in
[`scripts/`](scripts/).

| Forward (red) / reverse (blue) | Original holy numbers and their reversal |
|:---:|:---:|
| ![](scripts/figures/invertible_holy_numbers.png) | ![](scripts/figures/holy_numbers_reversal.png) |

## Installation

```julia
pkg> add InvertibleJansensLinkage
```

## Usage

```julia
using InvertibleJansensLinkage

fwd = INVERTIBLE_HOLY_NUMBERS_FORWARD
rev = INVERTIBLE_HOLY_NUMBERS_REVERSE

# Same link lengths, different ground pivot P3 = (a, l)
(fwd.a, fwd.l), (rev.a, rev.l)

# The foot locus turns in opposite directions
sign(metric_area(LinkageLocus(fwd))), sign(metric_area(LinkageLocus(rev)))

# Joint positions at crank angle θ
pos = LinkagePosition(fwd, 0.0)
pos.P8  # foot

# Reverse the original holy numbers by moving only P3
using StableRNGs
rev_raw = find_direction_reversal(HOLY_NUMBERS)
rev_opt = optimize_ground_point(rev_raw, deg2rad(140); rng=StableRNG(1))

# Draw
using Colors: RGB
draw("pair.png", MultipleLinkageAppearance([
    LinkageAppearance(fwd, 0.0, RGB(1, 0, 0)),
    LinkageAppearance(rev, 0.0, RGB(0, 0, 1)),
]))
draw("holy_numbers.gif", HOLY_NUMBERS)  # animation over one crank rotation
```

## Reproducing the results

The scripts have their own environment with a committed `Manifest.toml`.
From the repository root:

```sh
julia --project=scripts -e 'using Pkg; Pkg.instantiate()'
julia --project=scripts scripts/01_search.jl   # writes scripts/results/*.json
julia --project=scripts scripts/02_figures.jl  # writes scripts/figures/*
```

- `01_search.jl` optimizes the link lengths with the Quadratic Fitting Method
  ([QuadraticOptimizer.jl](https://github.com/hyrodium/QuadraticOptimizer.jl))
  around a given starting shape. Every random number comes from an RNG with a
  fixed seed written in the script. It reproduces
  `INVERTIBLE_HOLY_NUMBERS_FORWARD/REVERSE` bit for bit on Julia 1.12.
- The search is chaotic: rounding differences of about `1e-14` lead to a
  different optimum. Exact reproduction therefore needs the committed
  `Manifest.toml` (ForwardDiff, StaticArrays and IntervalSets are pinned in
  `scripts/Project.toml`) and the RNG streams used in the script
  (`MersenneTwister` and `Xoshiro` from Julia's `Random`). Julia does not
  guarantee these streams across Julia versions.
- `02_figures.jl` only reads the JSON files; it does not re-run the search.
- The package tests check that `scripts/results/invertible_holy_numbers.json`
  agrees with the constants shipped in the package.

## Citation

See [`CITATION.cff`](CITATION.cff).
