# The constants shipped with the package must match the output of
# scripts/01_search.jl, stored in scripts/results/.
const RESULTS_DIR = joinpath(pkgdir(InvertibleJansensLinkage), "scripts", "results")

linkage_from_json(d) = Linkage(SVector{13,Float64}([d[string(name)] for name in fieldnames(Linkage)]))

@testset "scripts/results matches constants" begin
    result = JSON.parsefile(joinpath(RESULTS_DIR, "invertible_holy_numbers.json"))
    best = result["qfm_best"]
    @test linkage_from_json(best["linkage_forward"]) == INVERTIBLE_HOLY_NUMBERS_FORWARD
    @test linkage_from_json(best["linkage_reverse"]) == INVERTIBLE_HOLY_NUMBERS_REVERSE
end
