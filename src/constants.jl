# Named constants for well-known linkage dimensions.

"""
    HOLY_NUMBERS::Linkage

Theo Jansen's original "holy numbers":

```
a=38, b=41.5, c=39.3, d=40.1, e=55.8, f=39.4,
g=36.7, h=65.7, i=49, j=50, k=61.9, l=-7.8, m=15
```
"""
const HOLY_NUMBERS = Linkage(38.0, 41.5, 39.3, 40.1, 55.8, 39.4, 36.7, 65.7, 49.0, 50.0, 61.9, -7.8, 15.0)

"""
    INVERSE_HOLY_NUMBERS::Linkage

A linkage whose foot locus turns in the opposite direction to
[`HOLY_NUMBERS`](@ref), i.e. it walks backward for the same crank rotation.
This is the default starting point of [`find_direction_forward`](@ref).
"""
const INVERSE_HOLY_NUMBERS = Linkage(40.3032353234769, 38.96413083262165, 36.174953693947494, 37.41506859950533, 53.56950344383935, 35.52894266922505, 35.49699981144841, 56.01995319484034, 51.30571976797063, 49.850323310522285, 58.464580029059135, -14.272468140326747, 15.0)

"""
    INVERTIBLE_HOLY_NUMBERS_FORWARD::Linkage

Forward-walking configuration of the invertible linkage found by the search in
`scripts/01_search.jl`.

[`INVERTIBLE_HOLY_NUMBERS_REVERSE`](@ref) has the same link lengths
(`b`–`k`, `m`); only the ground pivot `P3 = (a, l)` differs. Moving that single
pivot switches the walking direction.

At a ground-contact crank-angle width of 140°, the forward/reverse ground
heights differ by about 0.23 (in the units of `m = 15`).
"""
const INVERTIBLE_HOLY_NUMBERS_FORWARD = Linkage(46.6088000035458, 37.78799832337522, 57.17373999338919, 48.809765633391514, 58.095678401141576, 62.216908734844075, 43.16980102586044, 67.86149499244897, 49.2151621566482, 56.78762133897327, 80.29836716863163, -7.051014231254941, 15.0)

"""
    INVERTIBLE_HOLY_NUMBERS_REVERSE::Linkage

Reverse-walking configuration of the invertible linkage: identical to
[`INVERTIBLE_HOLY_NUMBERS_FORWARD`](@ref) except for the ground pivot
`P3 = (a, l)`.
"""
const INVERTIBLE_HOLY_NUMBERS_REVERSE = set_P3(INVERTIBLE_HOLY_NUMBERS_FORWARD, SVector(54.48572352449431, -6.473211035018313))
