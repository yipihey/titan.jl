@testset "Unscaled radiation residuals in a spectral step" begin
    cfg = Titan.Config.TitanConfig(radiation=Titan.Config.RadiationConfig(
        enabled=true,ngroups=2,edges_ev=[1.0]))
    L = Titan.Residuals.EqLayout(cfg)
    st = (;nz=2,step=10,r=[0.,1.,2.],E=[100. 1.; 100. 1.])
    # Poison other equations and boundary padding so incorrect strides fail.
    mid = fill(NaN,3*L.neqn)
    en = copy(mid)
    for i in (6,8,L.neqn+6,L.neqn+8)
        mid[i] = en[i] = 0.
    end
    mid[6] = en[6] = 1.
    # The outer shell has equal, opposite stage contributions in group 2.
    mid[L.neqn+8] = sqrt(2.)
    en[L.neqn+8] = -1/(1-1/sqrt(2.))
    audit(mode) = Experiment.radiation_budget(st,L,(;midpoint_rows=mid,endpoint_rows=en),
                                              (;ok=true,mode,dt_used=2.))
    report = audit(:trbdf2)
    @test report.centre_group1_erg ≈ 2.0
    @test report.signed_erg ≈ 2.0
    @test report.absolute_erg ≈ 6.0
    @test (report.shell,report.group) == (2,2)
    @test report.gross_erg ≈ 4.0
    @test report.relative ≈ 4/(2*4π/3*(8-1))
    # A previous rejected TR stage must never enter the fallback.
    empty!(mid)
    @test_throws ErrorException audit(:trbdf2)
    @test audit(:be) == audit(:be_fallback)
    @test audit(:be).signed_erg ≈ 2*(1+en[L.neqn+8])
    fill!(st.E,0.)
    @test isinf(audit(:be).relative)
    fill!(en,0.)
    @test ismissing(audit(:be).relative)
end
