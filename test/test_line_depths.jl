using Test
include("../scripts/line_depths.jl")

@testset "Line-only optical depth and spontaneous power" begin
    # A uniform sphere with signed absorption, a linear velocity field
    # and one-width mean Doppler shift on each radial leg.
    for a in (0.,1.,-1.)
        ray = radial_line([0.,3.],[0.,4.],[2sqrt(π)*a],[2.],[2.],[36π])
        @test ray.static ≈ 6a
        @test ray.moving ≈ 6a/ℯ
        @test ray.bound ≈ 6abs(a)
        @test ray.spont ≈ 72π
    end
    # Absorption and inversion cancel on the diameter but can still
    # produce a large depth at the inner tangent of the outer shell.
    pair = radial_line([0.,1.,2.],zeros(3),sqrt(π).*[1.,-1.],zeros(2),ones(2),ones(2))
    @test pair.static == pair.moving == 0
    @test pair.bound ≈ 2+2sqrt(3)
end

if !isempty(ARGS)
    @testset "Independent Einstein A reduction on a saved cloud" begin
        root,dir = ARGS
        tables = Experiment.H2Inputs.load(root)
        st,cfg,_ = Experiment.restore(dir)
        rows = line_depths(st,cfg,tables)
        model = tables.model
        @test length(rows) == 231
        for (i,tr) in enumerate(model.transitions)
            g = model.levels[tr.u].g/model.levels[tr.l].g
            τ = L = 0.
            for k in 1:st.nz
                n = _line_colliders(cfg,st.rho[k],st.x_chem[:,k],st.Y_nuc[:,k]).nH2
                nu = st.h2_pops[tr.u,k]*n
                nl = st.h2_pops[tr.l,k]*n
                b = sqrt(K_BOLTZ*st.T[k]/M_H)
                r1,r2 = st.r[k],st.r[k+1]
                dr = r2-r1
                τ += 2dr * tr.Aul*(C_LIGHT/tr.ν)^3*(g*nl-nu)/(8π*sqrt(π)*b)
                L += nu*tr.Aul*tr.ΔE*(4π/3)*(r2^3-r1^3)
            end
            # Two O(nz) reductions. Scale signed errors by a bound that
            # permits cancellation between positive and inverted shells.
            @test abs(τ-rows[i].tau_static) <= 2st.nz*eps()*rows[i].abs_bound
            @test rows[i].spontaneous_erg_s ≈ L rtol=2st.nz*eps()
            @test abs(rows[i].tau_systemic) <= rows[i].abs_bound
        end
    end
end
