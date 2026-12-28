function noh_metrics(hydro,nz)
    # 5b. Spherical Noh high-Mach shock (exact r_s = |u0| t / 3, ρ = 64 ρ0, T = T_RH)
    γ = 5.0 / 3.0
    R = 1e10; RIN = 0.0; ρ0 = 1e-10; T0 = 0.1; u0 = -1e6   # wall at r = 0 (regular centre, as the analytic solution requires); T0 = 0.1 K: Mach ~ 110 at the shock, so the infinite-Mach reference holds (T0 = 10 K gives Mach ~ 11, rho 3.5 % off)
    tend = 0.6 * R / abs(u0)
    cfg = TitanConfig(
        mesh         = MeshConfig(geometry = :spherical, mode = :eulerian, regular_centre = true),
        hydro        = hydro,
        radiation    = RadiationConfig(enabled = false),
        microphysics = MicrophysicsConfig(eos = :ideal, gamma_ideal = γ, mu_ideal = 1.0,
                                          kinetics = :none, include_deuterium = false,
                                          include_h2_ali = false, include_nucnet = false,
                                          include_neutrinos = false),
        convection   = ConvectionConfig(enabled = false),
        solver       = SolverConfig(integrator = :trbdf2, dt_init = 0.5,
                                    dt_min = 1e-4, dt_max = 50.0, t_stop = tend,
                                    max_steps = 4000, newton_tol = 1e-6, dterr_rtol = 0.03,
                                    use_krylov = false),
    )
    st = SimState(nz, cfg)
    st.r .= collect(range(RIN, R; length = nz + 1))
    st.rho .= ρ0
    st.T   .= T0
    st.u   .= u0
    st.u[1] = 0.0
    st.m[1] = 0.0
    for k in 1:nz
        st.m[k + 1] = st.m[k] + st.rho[k] * zone_volume(st.r[k], st.r[k + 1], true)
    end
    bc = BoundarySpec(inner_kind = :wall, outer_kind = :inflow,
                      u_outer = u0, rho_outer = ρ0, T_outer = T0)
    reason, _ = run!(st, cfg, bc)
    @test reason == :t_stop
    rs_exact = abs(u0) * st.time / 3.0
    rc = 0.5 .* (st.r[1:end-1] .+ st.r[2:end])
    ish = findlast(>(32.0 * ρ0), st.rho)
    @test ish !== nothing
    # shock position: interpolated rho = 32 rho0 crossing (zone-quantized rc[ish] is only good to ~1 zone/r_s = 5 %)
    rsh = ish < nz ? rc[ish] + (32.0 * ρ0 - st.rho[ish]) / (st.rho[ish + 1] - st.rho[ish]) * (rc[ish + 1] - rc[ish]) : rc[ish]
    T_rh = (γ - 1.0) * M_H * 0.5 * u0^2 / K_BOLTZ
    sel = findall(x -> 0.30 * rs_exact < x < 0.80 * rs_exact, rc)
    @test !isempty(sel)
    med_T = sort(st.T[sel] ./ T_rh)[(length(sel) + 1) ÷ 2]
    med_d = sort(st.rho[sel] ./ (64.0 * ρ0))[(length(sel) + 1) ÷ 2]
    return (;rsh,rs_exact,med_d,med_T,wall_T=st.T[1]/T_rh,wall_d=st.rho[1]/(64ρ0),steps=st.step)
end

function check_noh(hydro)
    (;rsh,rs_exact,med_d,med_T) = noh_metrics(hydro,100)
    @test abs(rsh / rs_exact - 1) <= 0.01
    @info "Noh 5b (T0 = 0.1 K, n = 100)" rsh_over_rs = rsh / rs_exact med_d med_T
    # The inner wall is at r = 0 (regular centre) because the analytic Noh solution requires it.  A finite RIN is a different
    # problem: flow onto a sphere, with a resolved hot low-density inner layer.
    # Production AV (av_zone = 2, cq2 = 1), T0 = 0.1 K, wall at r = 0, medians over 0.3-0.8 r_s, measured at n = 100 / 200 / 400 / 800:
    #   T/T_RH 1.129 / 1.062 / 1.031 / 1.015, rho/64rho0 0.999 / 0.998 / 0.997 / 0.999, r_s/r_exact (rho = 32 rho0 interp) 1.007 / 1.006 / 1.004 / 1.002.
    # The T excess over the plateau is a uniform over-pressure (P/P_ex = T/T_RH there), first order in dr (halves with n), plus the
    # wall-heating layer at the origin: rho/64rho0 at r/r_s = 0.1 is 0.76 / 0.88 / 0.93 / 0.96 and the zone-1 T/T_RH is
    # 1.80 / 1.73 / 1.58 / 1.56 for n = 100 / 200 / 400 / 800.  Bounds are the measured values plus a small margin.
    @test abs(med_d - 1) <= 0.01
    @test abs(med_T - 1) <= 0.14
end
