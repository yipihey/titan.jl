# A fixed-material rate experiment. Never edits or advances a saved state.
using Test, Titan
using Titan.Constants: C_LIGHT, DEFAULT_MG6_EDGES_EV, EV_ERG, H_PLANCK, M_H
using Titan.MultigroupRad: planck_group_fracs!
using Titan.PrimordialNet: get_photo_table, primordial_rhs
using Titan.AtomicData: h2_lw_shield

@testset "Direct H2 response when the LW field increases" begin
    # Rounded cloud conditions. Sweep across the Run 66 Newton tolerance
    # up to one unshielded dissociation time over the nominal interval.
    T, rho, x, h, tol = 800., 3e-14, 0.2, 1e9, 1e-6
    n = 0.5 * x * (rho * 0.75 / M_H)
    edges = collect(DEFAULT_MG6_EDGES_EV)
    pt = get_photo_table(6,edges)
    @test pt.g_lw == 3 && edges[2:3] == [11.2,13.58993546844375]
    width = (edges[3]-edges[2])*EV_ERG/H_PLANCK
    C = 1.38e-12 * C_LIGHT / (4π * 1e-21 * width)
    b = zeros(6)
    planck_group_fracs!(b,T,6,edges)

    function sample(E, column)
        field = zeros(6)
        field[3] = E
        sink = Ref{Titan.Residuals._H2Sources}()
        rhs = primordial_rhs(rho,T,1e-5,x,1e-6,0.,field,b,pt;
                             N_H2_col=column,h2_sources=sink)
        @test isfinite(rhs.dx_H2)
        return sink[].lw
    end
    for column in (0., 5e14, 5e20)
        shield = h2_lw_shield(column,T)
        @test 0 < shield <= 1
        dark = sample(0.,column)
        for exposure in (tol/1000, tol, 1000tol, 1.)
            E = exposure/(h*C)
            lit = sample(E,column)
            loss = h*(dark-lit)/n
            # Absolute rounding allowance scales with the two rates
            # being subtracted, including any reverse production.
            rounding = 16eps() * h*(abs(dark)+abs(lit))/n
            @test abs(loss-exposure*shield) <= rounding
            @test 0 < loss <= exposure+rounding
            if iszero(column) && exposure != tol
                @test (loss > tol) == (exposure > tol)
            end
        end
    end
end
