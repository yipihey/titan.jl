# A known kinetic increment below a single spacing of the total cloud energy.
module LedgerPrecision
using Titan, Test
using Titan.EnergyLedger: energy_snapshot, check_step_energy, check_trbdf2_energy
using Titan.MeshMotion: zone_volume

@testset "Sub-spacing energy increments" begin
    st,cfg,bc = Titan.ABN02.production(:eulerian;nz=8)
    st.u .= 0.0
    snapshot(s) = energy_snapshot(s,cfg;ext_halo=bc.ext_halo)
    e = snapshot(st)
    tick = eps(e.E_tot)
    dm(k) = BigFloat(st.rho[k])*zone_volume(st.r[k],st.r[k+1],true)
    # Interior nodes share both shell masses. Endpoints get half a shell.
    for j in (1,2,st.nz+1)
        mass = ((j > 1 ? dm(j-1) : 0) + (j <= st.nz ? dm(j) : 0))/2
        t = copy(st)
        t.u[j] = sqrt(Float64(tick/(4mass)))
        expected = Float64(mass*BigFloat(t.u[j])^2/2)
        @test 0 < expected < tick/4
        @test snapshot(t).E_tot - e.E_tot != expected
        # Allow the rounding of the few double-length component additions
        # at the absolute energy scale. No division by a nearly zero change.
        bound = 16eps(Float64)*tick
        @test abs(check_step_energy(st,t,cfg,bc,1.,1.).dE_tot - expected) <= bound
        @test abs(check_trbdf2_energy(t,st,st,cfg,bc,1.).dE_tot + expected) <= bound
    end
    @test iszero(check_step_energy(st,st,cfg,bc,1.,1.).dE_tot)
end
end
