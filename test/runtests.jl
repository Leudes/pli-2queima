using Test

include(joinpath(@__DIR__, "..", "burning2_pli_warmstart.jl"))

@testset "Seleção entre as quatro construções" begin
    estrela = star_graph(5)
    regra, rodadas, fontes, estados = selecionar_construcao(estrela)
    @test regra == "folhas_soma"
    @test rodadas == 4
    @test fontes == [(1, 2), (2, 3), (3, 4), (4, 5)]
    @test all(last(estados))

    # No triângulo há empate nos três critérios de seleção.
    regra, rodadas, _, _ = selecionar_construcao(complete_graph(3))
    @test regra == "folhas_soma"
    @test rodadas == 3
end
