# Isolate the radiation energy advected into the outermost zone by varying
# only the incident bath. Identical states cancel gas and diffusive terms.
function test_inflow(ledger)
    st,cfg,bc = Titan.ABN02.production(:eulerian;nz=8)
    function bath(temp)
        fields = fieldnames(typeof(bc))
        data = NamedTuple{fields}(map(k -> getfield(bc,k), fields))
        Titan.BoundarySpec(; merge(data,(T_rad_outer=temp,))...)
    end
    dt = 100.0
    work(temp) = ledger.check_step_energy(st,st,cfg,bath(temp),dt,1.0).flux_work
    expected = 4π * st.r[end]^2 * st.u[end] * Titan.Constants.A_RAD * 100.0^4 * dt
    @test work(100.0)-work(0.0) ≈ expected rtol=1e-12
    st.u[end] = abs(st.u[end])
    @test work(100.0) == work(0.0)
end
