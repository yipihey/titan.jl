using Test, Titan, Titan.Config, Titan.State, Titan.ExplorerFrame
using Titan.Residuals: BoundarySpec

@testset "Nuclear mass fraction error before Float32 conversion" begin
    cfg = TitanConfig()
    st = SimState(3,cfg;nnuc=length(Titan.Composition.AA))
    y = st.Y_nuc
    fill!(y,0.)
    y[1,:] .= 1
    y[2,1] = 2.0^-60
    y[1,2] -= 2.0^-30
    y[end,3] = 2.0^-32
    err = [Titan.ExplorerFrame._baryon_error(y,k) for k in 1:3]
    @test err == [2.0^-59,-2.0^-30,2.0^-32]
    @test Float32.(y[1,:]) == ones(Float32,3)
    cols = [("test","test",ones(3)),("baryon_error","error",err)]
    append!(cols,[("mom_mass_term","mass",ones(3)),("mom_du_dt","rate",zeros(3))])
    for n in (1,2,4)
        mktempdir() do dir
            rec = recorder_open(dir)
            bc = BoundarySpec()
            st.step = 0
            record_frame!(rec,st,cfg;bc,frame=ExplorerFrameData(cols[1:n],["step"],[0.]))
            rec = recorder_open(dir;restart_step=0)
            st.step = 1
            record_frame!(rec,st,cfg;bc,frame=ExplorerFrameData(cols,["step"],[1.]))
            @test length(rec.keys)==n
            expected = vcat((col[3] for col in cols[1:n])...)
            @test reinterpret(Float32,read(joinpath(dir,"frames.f32"))) == repeat(Float32.(expected),2)
            st.step = 2
            bad = [("wrong","test",ones(3)),cols[2:end]...]
            @test_throws ErrorException record_frame!(rec,st,cfg;bc,frame=ExplorerFrameData(bad,["step"],[2.]))
        end
    end
end
