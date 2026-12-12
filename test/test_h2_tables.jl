# Optional verification using the seven pinned external files. Run separately
# because the unmodified archived reference uses globals in Main.
using Test
include("../scripts/h2_reference.jl")

@testset "v1 line and collision data" begin
    root = only(ARGS)
    tables = H2Inputs.load(root)
    _,lv = load_reference(root)
    ref = v2_model(lv)
    model = tables.model
    @test length(model.levels) == 63
    @test length(model.transitions) == 231
    @test model.idx_of == ref.idx_of
    @test model.ortho_idx == ref.ortho_idx
    @test model.para_idx == ref.para_idx
    @test model.transitions == ref.transitions
    @test all(k -> getproperty.(model.levels,k) == getproperty.(ref.levels,k),
              (:v,:J,:g,:E_erg,:ortho))
    @test map(x->length(x.pairs),values(tables.collisions)) == (844,529,44,361,421)
    Q = zeros(63,63)
    refQ = similar(Q)
    # Each collider in isolation. Compare every element including structural zeros.
    for (name,t) in pairs(tables.collisions)
        grid = lv.colls[name].Tg
        midpoint = sqrt.(grid[1:end-1].*grid[2:end])
        @test t.logT == log.(grid)
        for T in [grid;midpoint;first(grid)/2;2last(grid)]
            H2Levels.collrates!(fill!(refQ,0.0),lv,T,[name=>1.0])
            V2.downward!(Q,tables,T,Float64(name==:H),Float64(name in (:H2o,:H2p)),
                         Float64(name==:He),Float64(name==:Hp),Float64(name==:H2o))
            @test all(Q[i,j] == (i > j ? refQ[i,j] : 0.0) for i in axes(Q,1),j in axes(Q,2))
        end
    end
    @test_throws ErrorException H2Inputs.load(mktempdir())
    @test_throws ArgumentError V2.downward!(Q,tables,0.,1.,1.,1.,1.,0.5)
    @test_throws ArgumentError V2.downward!(Q,tables,100.,1.,1.,1.,1.,1.01)
end
