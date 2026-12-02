@testset "draw" begin
    mktempdir() do dir
        @testset "static image of a Linkage" begin
            for ext in ("png", "svg")
                path = joinpath(dir, "linkage.$ext")
                draw(path, HOLY_NUMBERS, 0.0)
                @test filesize(path) > 0
            end
        end

        @testset "overlaid forward/reverse pair" begin
            appearance = MultipleLinkageAppearance([
                LinkageAppearance(INVERTIBLE_HOLY_NUMBERS_FORWARD, 0.0, Colors.RGB(1, 0, 0)),
                LinkageAppearance(INVERTIBLE_HOLY_NUMBERS_REVERSE, 0.0, Colors.RGB(0, 0, 1)),
            ])
            path = joinpath(dir, "pair.png")
            draw(path, appearance)
            @test filesize(path) > 0
            @test !isempty(repr(MIME("image/png"), appearance))
        end

        @testset "in-memory drawing" begin
            @test !isempty(repr(MIME("image/png"), HOLY_NUMBERS))
            @test !isempty(repr(MIME("image/png"), LinkageAppearance(HOLY_NUMBERS, 1.0, Colors.RGB(0, 0, 0))))
        end

        @testset "animated GIF" begin
            path = joinpath(dir, "linkage.gif")
            draw(path, HOLY_NUMBERS; n=6)
            @test filesize(path) > 0
        end
    end
end
