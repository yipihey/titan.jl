# NOTE: this script targets the PRE-port tree (0bea314, old av_coeff/av_linear keys) for the "old" mode; it does not run on the tensor-AV config keys.
# Shock-width / post-shock error metrics for the Sod (planar Lagrangian, 100 zones) and spherical Noh (50 zones) tests of
# test_phase1.jl.  Usage:  julia --project=. scripts/av_shock_metrics.jl new|old [noh_nz=50]
# "old" = pre-port von Neumann-Richtmyer AV (av_coeff = 2, av_linear = 0.15 Sod; av_coeff = 0.05 Noh), run from a checkout of 0bea314.
using Titan, Titan.Constants, Titan.Residuals, Titan.MeshMotion, ForwardDiff
const MODE = ARGS[1]
include(joinpath(@__DIR__, "..", "test", "_sod_exact.jl"))

function hydro(kind, nz)
    if MODE == "old"
        return kind == :sod ? HydroConfig(gravity = :none; av_coeff = 2.0, av_linear = 0.15) : HydroConfig(gravity = :none; av_coeff = 0.05, av_linear = 0.0)
    else
        return HydroConfig(gravity = :none)          # production AV: av_zone = 2, cq2 = 1 (proto AVZONE=2, AVTENSION=0)
    end
end

function sod()
    nz = 100; γ = 1.4; μu = K_BOLTZ / M_H
    cfg = TitanConfig(mesh = MeshConfig(geometry = :planar, mode = :lagrangian, regular_centre = false), hydro = hydro(:sod, nz),
        radiation = RadiationConfig(enabled = false),
        microphysics = MicrophysicsConfig(eos = :ideal, gamma_ideal = γ, mu_ideal = μu, kinetics = :none, include_deuterium = false,
                                          include_h2_ali = false, include_nucnet = false, include_neutrinos = false),
        convection = ConvectionConfig(enabled = false),
        solver = SolverConfig(integrator = :trbdf2, dt_init = 2e-3, dt_min = 1e-6, dt_max = 1e-2, t_stop = 0.2, max_steps = 500,
                              newton_tol = 1e-9, dterr_rtol = 0.02, use_krylov = true))
    st = SimState(nz, cfg); st.r .= collect(range(0.0, 1.0; length = nz + 1))
    for k in 1:nz
        xc = 0.5 * (st.r[k] + st.r[k+1]); st.rho[k] = xc < 0.5 ? 1.0 : 0.125; st.T[k] = (xc < 0.5 ? 1.0 : 0.1) / st.rho[k]
    end
    st.m .= [0.0; cumsum(st.rho .* diff(st.r))]
    bc = BoundarySpec(inner_kind = :wall, outer_kind = :wall)
    reason, nsteps = run!(st, cfg, bc)
    dx = diff(st.r); xc = 0.5 .* (st.r[1:end-1] .+ st.r[2:end])
    ex = [_sod_exact(x, st.time) for x in xc]
    rho_ex = [e[1] for e in ex]; p_ex = [e[3] for e in ex]
    p_num = [ideal_eos(st.rho[k], st.T[k], cfg)[1] for k in 1:nz]
    l1ρ = sum(abs.(st.rho .- rho_ex) .* dx) / sum(rho_ex .* dx); l1p = sum(abs.(p_num .- p_ex) .* dx) / sum(p_ex .* dx)
    # shock: exact jump ρ*R = 0.26557 -> 0.125 ; width = zones with ρ in the 10-90 % band of the jump, contiguous around the front
    ρs = rho_ex[findlast(>(0.2), rho_ex)]; ρR = 0.125; lo = ρR + 0.1 * (ρs - ρR); hi = ρR + 0.9 * (ρs - ρR)
    ish = findlast(>(0.5 * (ρs + ρR)), st.rho)
    wz = count(k -> lo < st.rho[k] < hi, max(1, ish - 6):min(nz, ish + 6))
    # plateau between contact and shock (exact ρ = ρ*R, p = p*): average relative error away from both edges by 5 zones
    ipl = findall(k -> abs(rho_ex[k] - ρs) < 1e-12, 1:nz); pl = ipl[6:end-5]
    eρ = sum(abs.(st.rho[pl] ./ rho_ex[pl] .- 1)) / length(pl); ep = sum(abs.(p_num[pl] ./ p_ex[pl] .- 1)) / length(pl)
    println("SOD $MODE: steps=$nsteps reason=$reason  L1rho=$(round(l1ρ, sigdigits = 4)) L1p=$(round(l1p, sigdigits = 4))  shock_width_zones(10-90)=$wz  plateau_err rho=$(round(eρ, sigdigits = 3)) p=$(round(ep, sigdigits = 3)) (n=$(length(pl)))")
end

function noh()
    nz = length(ARGS) >= 2 ? parse(Int, ARGS[2]) : 50; γ = 5.0 / 3.0; R = 1e10; RIN = 0.01R; ρ0 = 1e-10; T0 = 10.0; u0 = -1e6; tend = 0.6R / abs(u0)
    cfg = TitanConfig(mesh = MeshConfig(geometry = :spherical, mode = :eulerian, regular_centre = false), hydro = hydro(:noh, nz),
        radiation = RadiationConfig(enabled = false),
        microphysics = MicrophysicsConfig(eos = :ideal, gamma_ideal = γ, mu_ideal = 1.0, kinetics = :none, include_deuterium = false,
                                          include_h2_ali = false, include_nucnet = false, include_neutrinos = false),
        convection = ConvectionConfig(enabled = false),
        solver = SolverConfig(integrator = :trbdf2, dt_init = 0.5, dt_min = 1e-4, dt_max = 50.0, t_stop = tend, max_steps = 4000,
                              newton_tol = 1e-6, dterr_rtol = 0.03, use_krylov = false))
    st = SimState(nz, cfg); st.r .= collect(range(RIN, R; length = nz + 1)); st.rho .= ρ0; st.T .= T0; st.u .= u0; st.u[1] = 0.0; st.m[1] = 0.0
    for k in 1:nz; st.m[k+1] = st.m[k] + st.rho[k] * zone_volume(st.r[k], st.r[k+1], true); end
    bc = BoundarySpec(inner_kind = :wall, outer_kind = :inflow, u_outer = u0, rho_outer = ρ0, T_outer = T0)
    reason, nsteps = run!(st, cfg, bc)
    rs = abs(u0) * st.time / 3.0; rc = 0.5 .* (st.r[1:end-1] .+ st.r[2:end])
    ish = findlast(>(32.0 * ρ0), st.rho)
    T_rh = (γ - 1.0) * M_H * 0.5 * u0^2 / K_BOLTZ
    sel = findall(x -> 0.30 * rs < x < 0.80 * rs, rc)
    medT = sort(st.T[sel] ./ T_rh)[(length(sel) + 1) ÷ 2]; medd = sort(st.rho[sel] ./ (64ρ0))[(length(sel) + 1) ÷ 2]
    lo = 6.4ρ0; hi = 57.6ρ0
    wz = count(k -> lo < st.rho[k] < hi, max(1, ish - 6):min(nz, ish + 6))
    # post-shock plateau error vs exact (ρ = 64ρ0 for planar-cold Noh spherical, T = T_rh): median |err| over 0.3-0.8 rs
    eρ = sum(abs.(st.rho[sel] ./ (64ρ0) .- 1)) / length(sel); eT = sum(abs.(st.T[sel] ./ T_rh .- 1)) / length(sel)
    println("NOH $MODE: steps=$nsteps reason=$reason  r_shock/r_exact=$(round(rc[ish] / rs, sigdigits = 4))  med_rho/64rho0=$(round(medd, sigdigits = 4)) med_T/T_RH=$(round(medT, sigdigits = 4))  mean|err| rho=$(round(eρ, sigdigits = 3)) T=$(round(eT, sigdigits = 3))  shock_width_zones(10-90)=$wz")
end
sod(); noh()
