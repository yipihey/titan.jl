module NuclearBandChecks
using Test, Titan
using Titan.Residuals: EqLayout, build_old_stage, compute_scales, idx_Y
using Titan.NewtonKrylov: NKWorkspace, assemble_band!
using Titan.NucNet: I_D, I_HE3

@testset "Active deuterium to helium-3 derivative in the compressed band" begin
    s,cfg,bc = Titan.ABN02.production(:eulerian;nz=12)
    # Reproduce the temperature regime of the 300-shell core without
    # redistributing its private checkpoint. Primordial abundances keep
    # the composition-change trigger inactive. Only test the Jacobian.
    s.T[1] = 4.6e5
    s.rho[1] = 4.8
    for k in 1:s.nz
        s.m[k+1] = s.m[k] + s.rho[k]*Titan.MeshMotion.zone_volume(s.r[k],s.r[k+1],true)
    end
    L = EqLayout(cfg)
    @test cfg.solver.precond_schur_nuc && s.Y_nuc[I_D,1] > 0
    opts = Titan.Config.config_to_dict(cfg)
    opts["solver"]["precond_schur_nuc"] = false
    full = Titan.Config.config_from_dict(opts)
    function column(c)
        nk = NKWorkspace(L.neqn,s.nz+1)
        dt = 1.0e8
        old = build_old_stage(s,c)
        sc = compute_scales(s,c;dt)
        assemble_band!(nk,s,old,sc,c,bc,L,dt,1.0;precond_only=true)
        nk.E[3][idx_Y(L,I_HE3),idx_Y(L,I_D),1]
    end
    reference = column(full)
    @test isfinite(reference) && !iszero(reference)
    @test column(cfg) == reference
end
end
