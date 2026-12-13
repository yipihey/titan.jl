# Isolate the radiation energy advected into the outermost zone by varying
# only the incident bath. Match the wall illumination in each subtraction
# because the angular pressure itself responds to the incident light.
function test_inflow(ledger)
    st,cfg,bc = Titan.ABN02.production(:eulerian;nz=8)
    function boundary(;kwargs...)
        fields = fieldnames(typeof(bc))
        data = NamedTuple{fields}(map(k -> getfield(bc,k), fields))
        Titan.BoundarySpec(; merge(data,kwargs)...)
    end
    dt = 100.0
    mechanical(b) = ledger.check_step_energy(st,st,cfg,b,dt,1.0).flux_work
    work(temp) = mechanical(boundary(T_rad_outer=temp)) -
                 mechanical(boundary(outer_kind=:wall,T_rad_outer=temp))
    expected = 4π * st.r[end]^2 * st.u[end] * Titan.Constants.A_RAD * 100.0^4 * dt
    @test work(100.0)-work(0.0) ≈ expected rtol=1e-12
    st.u[end] = abs(st.u[end])
    @test work(100.0) == work(0.0)

    # Subtract the identical prescribed-velocity face with its mass
    # flux switched off. AV, pressure of the photon bath and diffusion
    # cancel. The pressure work at the open face uses the adjacent cell.
    st.w[end-1] = 1e4
    old = Titan.Residuals.build_old_stage(st,cfg)
    pressure = old.p_gas[end] + old.P_turb[end]
    advected(x,Y) = Titan.Residuals.eval_eos(bc.rho_outer,bc.T_outer,cfg;x_chem=x,Y_nuc=Y)[2]
    e_in = advected(st.x_chem[:,end],st.Y_nuc[:,end])
    area = 4π*st.r[end]^2
    wall = boundary(outer_kind=:wall,T_rad_outer=0.0)
    for u in (bc.u_outer,-bc.u_outer)
        st.u[end] = u
        density,energy,rad = u < 0 ? (bc.rho_outer,e_in,0.) :
            (st.rho[end],old.e_int[end],sum(st.E[:,end]))
        expected = dt*area*u*(pressure + density*(energy + u^2/2) + rad)
        @test mechanical(boundary(T_rad_outer=0.0))-mechanical(wall) ≈ expected rtol=1e-12
    end

    # Extrapolating mass fractions directly is wrong if zone mass changes.
    st.u[end] = bc.u_outer
    mid = copy(st)
    mid.rho[end] *= 1.2
    mid.x_chem[Titan.PrimordialNet.I_HP,end] *= 1.1
    history = Titan.Trbdf2.combine_bdf2_old(st,mid,cfg;bc)
    @test history !== nothing
    @test ledger._incoming_energy(mid,st,cfg,bc,st) ==
        advected(history.x_chem[:,end],history.Y_nuc[:,end])
    fixed = boundary(x_outer=st.x_chem[:,end],Y_outer=st.Y_nuc[:,end])
    @test ledger._incoming_energy(mid,st,cfg,fixed,st) == e_in
end
