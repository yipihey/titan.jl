# Artificial viscosity = TITAN tensor viscosity (popiii-proto TitanResid.jl lines 202-213, momentum rows ~367, energy
# rows: TitanResidFast.jl ECOMPAT `qf (vhi - vlo)`).  Standalone:  julia -t 4 --project=. test/test_av_tensor.jl
using Test
using LinearAlgebra
using ForwardDiff
using Titan
using Titan.Constants
using Titan.Residuals
using Titan.MeshMotion
using Titan.EnergyLedger
using Titan.NewtonKrylov
using Titan.IO
using HDF5
include(joinpath(@__DIR__, "..", "scripts", "migrate_checkpoint_av.jl"))

const _γ_av = 5.0 / 3.0
function _av_cfg(; cq1 = 0.3, cq2 = 1.0, av_zone = 2.0, cqvis = 4.0 / 3.0, on = true, geometry = :spherical)
    TitanConfig(
        mesh         = MeshConfig(geometry = geometry, mode = :lagrangian, regular_centre = geometry == :spherical),
        hydro        = HydroConfig(gravity = :none, av_zone = av_zone, cq1 = on ? cq1 : 0.0,
                                   cq2 = on ? cq2 : 0.0, cqvis = cqvis),
        radiation    = RadiationConfig(enabled = false),
        microphysics = MicrophysicsConfig(eos = :ideal, gamma_ideal = _γ_av, mu_ideal = K_BOLTZ / M_H, kinetics = :none,
                                          include_deuterium = false, include_h2_ali = false,
                                          include_nucnet = false, include_neutrinos = false),
        convection   = ConvectionConfig(enabled = false),
    )
end

# Smooth spherical state, dimensionless units (p = ρT).  `uprof(r)` gives the node velocity.
function _av_state(cfg, nz, uprof; shift = 0.0)
    st = SimState(nz, cfg)
    x = collect(range(0.0, 1.0; length = nz + 1))
    st.r .= x .+ 0.02 .* sin.(2π .* x) .* x .* (1 .- x) .+ shift .* x .* (1 .- x)    # mildly non-uniform
    for k in 1:nz
        rc = 0.5 * (st.r[k] + st.r[k + 1])
        st.rho[k] = 1.0 + 0.4 * sin(5rc + shift)
        st.T[k]   = 1.0 + 0.3 * cos(4rc + 2shift)
    end
    for j in 2:nz + 1; st.u[j] = uprof(st.r[j]); end
    st.u[1] = 0.0
    st.m .= [0.0; cumsum([st.rho[k] * zone_volume(st.r[k], st.r[k + 1], true) for k in 1:nz])]
    return st
end

_rows(cfg, st, old, bc, dt, θ) = begin
    L = EqLayout(cfg); n = L.neqn * (st.nz + 1)
    R = zeros(n)
    Residuals.residual!(R, zeros(n), st, old, Residuals.compute_scales(st, cfg), cfg, bc, L, dt, θ)
    (R, L)
end

@testset "AV: TITAN tensor viscosity" begin
    @testset "per-zone q, viscous force, heating == proto formulas (rel 1e-12)" begin
        nz = 20
        # compression, expansion, and u = c/r² (A u = const ⇒ div = 0 exactly) with du < 0 in zones 8:12
        uprof(r) = 0.8 * sin(7r) * r + 0.0
        for θ in (1.0, 0.55)
            cfg_on  = _av_cfg(cqvis = 1.0e3); cfg_off = _av_cfg(cqvis = 1.0e3, on = false)   # large cqvis: viscous terms dominate the row round-off
            st = _av_state(cfg_on, nz, uprof)
            for j in 8:13; st.u[j] = 0.02 / st.r[j]^2; end                 # div = 0 zones (8..12), du < 0
            st0 = θ == 1.0 ? copy(st) : _av_state(cfg_on, nz, r -> 0.9 * sin(6r) * r; shift = 0.03)
            if θ != 1.0; for j in 8:13; st0.u[j] = 0.021 / st0.r[j]^2; end; end
            bc = BoundarySpec(inner_kind = :wall, outer_kind = :free, p_outer = 0.5)
            old = build_old_stage(st0, cfg_on); dt = 1e-3
            R1, L = _rows(cfg_on, st, old, bc, dt, θ); R0, _ = _rows(cfg_off, st, old, bc, dt, θ)
            ΔR = R1 .- R0
            nb = nz + 1; neqn = L.neqn
            # ---- proto transcription (per steradian: rmu = r², dvol = Δ(r³)/3), θ-stage values
            mix(a, b) = θ .* a .+ (1 - θ) .* b
            r = mix(st.r, st0.r); u = mix(st.u, st0.u); d = mix(st.rho, st0.rho); T = mix(st.T, st0.T)
            as = [Residuals.eval_eos(d[k], T[k], cfg_on)[3] for k in 1:nz]
            xmu = 2.0; xmu4 = 0.25xmu; rmu = r .^ 2
            dvol = [(r[k+1]^3 - r[k]^3) / 3 for k in 1:nz]
            p = (av_zone = 2.0, cq1 = 0.3, cq2 = 1.0, cqvis = 1.0e3)
            f1(xk, xp, uk, up) = (up - uk) / (xp - xk) - xmu4 * (up / xp + uk / xk)
            qf = zeros(nz); dudr = zeros(nz); divs = zeros(nz)
            for k in 1:nz
                uk_over_rk = k == 1 ? u[2] / r[2] : u[k] / r[k]           # proto REGULAR_CENTRE `uor`
                dudr[k] = (u[k+1] - u[k]) / (r[k+1] - r[k]) - xmu4 * (u[k+1] / r[k+1] + uk_over_rk)
                ql = p.av_zone * (r[k+1] - r[k])                          # proto AVZONE = 2 (TitanResidFast l.1588)
                div = (rmu[k+1] * u[k+1] - rmu[k] * u[k]) / dvol[k]; divs[k] = div
                qv = (div < 0 && dudr[k] < 0) ? div : 0.0                 # proto AVTENSION = 0 (TitanResidFast l.1595)
                qm = ql * (p.cq1 * as[k] - p.cq2 * ql * qv)
                qf[k] = -p.cqvis * d[k] * qm * dudr[k]
            end
            r1(k) = r[k]^(-0.5xmu); r3(k) = ((r[k] + r[k+1]) / 2)^(1.5xmu)
            force(k) = k == nb ? -r1(k) * r3(k - 1) * qf[k-1] : r1(k) * (r3(k) * qf[k] - r3(k - 1) * qf[k-1])
            heat_compat(k) = begin
                vlo = k == 1 ? rmu[1] * u[1] : r3(k) * r[k]^(-0.5xmu) * u[k]
                vhi = r3(k) * r[k+1]^(-0.5xmu) * u[k+1]               # outer node has a momentum row (free)
                qf[k] * (vhi - vlo)
            end
            heat_proto(k) = qf[k] * dudr[k] * dvol[k]                  # TitanResid.jl non-compat row
            c4π = 4π
            errF = maximum(abs(ΔR[(j-1)*neqn + L.iu] - c4π * force(j)) / (c4π * abs(force(j)) + 1e-300) for j in 2:nb)
            hmax = maximum(abs(c4π * heat_compat(k)) for k in 1:nz)      # ΔR = R1 - R0 carries round-off of the O(1) row terms
            errH = maximum(abs(ΔR[(k-1)*neqn + L.it] - c4π * heat_compat(k)) / (c4π * abs(heat_compat(k)) + 1e-8 * hmax) for k in 2:nz)
            @test errF < 1e-12
            @test errH < 1e-12
            @test abs(ΔR[L.it]) == 0.0 && qf[1] == 0.0                # zone 1: u/r limit ⇒ dudr = 0, no stress at the centre
            # row term qf(vhi-vlo) = -cqvis ρ qm dudr² 4π r̄² Δr ≤ 0 (sits on the LHS), i.e. heating = -row term ≥ 0, no clamp
            @test all(ΔR[(k-1)*neqn + L.it] <= 1e-10 * hmax for k in 1:nz) && all(heat_compat(k) <= 0 for k in 1:nz)
            # compatible heating differs from proto's qf·dudr·dvol only by the O(Δr²/r²) quadrature of r̄²Δr vs Δ(r³)/3
            relcomp = maximum(abs(heat_compat(k) - heat_proto(k)) / abs(heat_proto(k)) for k in 3:nz-2 if abs(heat_proto(k)) > 0)
            @info "AV validation θ=$θ" max_rel_force=errF max_rel_heat=errH compat_vs_dudr_dvol=relcomp ndiv_neg=count(<(0), divs) ndiv_pos=count(>(0), divs) nzero=count(z -> abs(z) < 1e-10, divs[8:12])
            @test count(<(0), divs) > 2 && count(>(0), divs) > 2
            @test relcomp < 0.05
            # sums: Σ_j u_j F_j + Σ_k heat_k = boundary power (here A1 u1 qf1 = 0): exact total-energy cancellation
            uθ = u; work = sum(uθ[j] * c4π * force(j) for j in 2:nb); heat = sum(c4π * heat_compat(k) for k in 1:nz)
            @test abs(work + heat) < 1e-12 * (abs(work) + abs(heat) + 1e-300)
        end
    end

    # proto AVTENSION = 0: qv = div if (div < 0 && dudr < 0) else 0; qf ∝ dudr, so q is continuous at both switches.
    for fam in (:div0, :dudr0)
    @testset "continuity of residual rows through $(fam == :div0 ? "div = 0 (dudr < 0)" : "dudr = 0 (div < 0)") and J·v consistency on both sides" begin
        nz = 20; kz = 10; θ = 1.0; dt = 1e-3
        cfg = _av_cfg()
        bc = BoundarySpec(inner_kind = :wall, outer_kind = :free, p_outer = 0.5)
        # :div0   u = c/r² on nodes kz, kz+1 (A u = const ⇒ div(kz) = 0, dudr < 0); u_{kz+1} *= (1+s)
        # :dudr0  u = -0.8 r on nodes kz, kz+1 (homologous ⇒ u/r equal ⇒ dudr(kz) = 0, div < 0); u_{kz+1} *= (1+s)
        function state_s(s)
            st = _av_state(cfg, nz, r -> 0.3 * sin(7r) * r)
            for j in kz:(kz + 1); st.u[j] = fam == :div0 ? 2.0 / st.r[j]^2 : -0.8 * st.r[j]; end
            st.u[kz + 1] *= (1 + s)
            st
        end
        function rows(s)
            st = state_s(s); old = build_old_stage(state_s(0.0), cfg)
            _rows(cfg, st, old, bc, dt, θ)
        end
        st0 = state_s(0.0)
        div0 = (4π * st0.r[kz+1]^2 * st0.u[kz+1] - 4π * st0.r[kz]^2 * st0.u[kz]) / zone_volume(st0.r[kz], st0.r[kz+1], true)
        dudr0 = (st0.u[kz+1] - st0.u[kz]) / (st0.r[kz+1] - st0.r[kz]) - 0.5 * (st0.u[kz+1] / st0.r[kz+1] + st0.u[kz] / st0.r[kz])
        if fam == :div0
            @test abs(div0) < 1e-9 && dudr0 < 0
        else
            @test abs(dudr0) < 1e-9 && div0 < 0
        end
        ε = 1e-14
        Rm, _ = rows(-ε); Rp, _ = rows(+ε)
        jump = maximum(abs.(Rp .- Rm)) / maximum(abs.(Rp))
        slope_scale = maximum(abs.(rows(1e-3)[1] .- rows(-1e-3)[1])) / maximum(abs.(Rp))
        @info "AV continuity $fam" jump_over_scale=jump finite_diff_scale_1e3=slope_scale
        @test jump < 1e-12
        ss = range(-2e-3, 2e-3; length = 81)
        Rs = [rows(s)[1] for s in ss]
        maxstep = maximum(maximum(abs.(Rs[i+1] .- Rs[i])) for i in 1:length(ss)-1)
        slope_abs = slope_scale * maximum(abs.(Rp)) / 2e-3
        @test maxstep < 20 * slope_abs * (ss[2] - ss[1])                      # no O(1) jump: bounded by ~Lipschitz × Δs
        for s in (-3e-4, 3e-4)
            st = state_s(s); old = build_old_stage(state_s(0.0), cfg)
            chk = nkcheck(st, old, cfg, bc, dt, θ)
            @info "AV nkcheck (AD vs FD J·v) $fam" s max_rel_err=chk.max_rel_err
            @test chk.max_rel_err < 1e-5
        end
    end
    end

    @testset "energy ledger closes with viscous work (Eulerian-free Lagrangian planar+spherical, θ = 1 and 0.5)" begin
        nz = 16
        for geom in (:planar, :spherical), θ in (1.0, 0.5)
            cfg = _av_cfg(geometry = geom)
            st = if geom == :spherical
                _av_state(cfg, nz, r -> -0.9 * r * (1 + 0.2 * sin(9r)))
            else
                s = SimState(nz, cfg); s.r .= collect(range(0.0, 1.0; length = nz + 1))
                s.rho .= [1.0 + 0.3 * sin(k) for k in 1:nz]; s.T .= [1.0 + 0.2 * cos(k) for k in 1:nz]
                for j in 2:nz; s.u[j] = -0.8 * sin(3 * s.r[j]) * (1 + 0.3 * sin(11 * s.r[j])); end
                s.m .= [0.0; cumsum(s.rho .* diff(s.r))]; s
            end
            st.u[end] = 0.0
            bc = BoundarySpec(inner_kind = :wall, outer_kind = :wall)
            old = build_old_stage(copy(st), cfg)
            L = EqLayout(cfg); nk = NKWorkspace(L.neqn, nz + 1)
            st_new = copy(st)
            res = newton_solve!(st_new, old, nk, cfg, bc, L, 1e-3, θ)
            @test res.converged
            rep = check_step_energy(st, st_new, cfg, bc, 1e-3, θ)
            @info "AV ledger" geom θ rel_imbalance = rep.rel_imbalance
            @test rep.rel_imbalance < 1e-10
        end
    end

    @testset "config validation and old-checkpoint migration" begin
        for (k, v) in ((:av_zone, -1.0), (:cq1, -0.1), (:cq2, -1.0), (:cqvis, NaN))
            @test_throws ArgumentError validate_config(TitanConfig(hydro = HydroConfig(; gravity = :none, k => v)))
        end
        cfg = _av_cfg(); st = _av_state(cfg, 8, r -> 0.1 * r)
        mktempdir() do dir
            new = joinpath(dir, "new.h5"); old = joinpath(dir, "old.h5"); mig = joinpath(dir, "mig.h5")
            save_checkpoint(new, st, cfg)
            cp(new, old)
            h5open(old, "r+") do f
                t = read_attribute(f, "config_toml")
                t = replace(t, r"(av_zone|cq1|cq2|cqvis) = [^\n]*\n" => "")      # an old file has none of the new keys
                t = replace(t, "[hydro]\n" => "[hydro]\nav_coeff = 2.0\nav_linear = 0.15\nav_zone_width = true\n")
                delete_attribute(f, "config_toml"); write_attribute(f, "config_toml", t)
            end
            err = try load_checkpoint(old); nothing catch e; sprint(showerror, e) end
            @test err !== nothing && occursin("migrate_checkpoint_av.jl", err)
            @test_throws ErrorException migrate_checkpoint_av(old, old)       # never in place
            migrate_checkpoint_av(old, mig)
            st2, cfg2 = load_checkpoint(mig)
            @test cfg2.hydro.av_zone == 2.0 && cfg2.hydro.cq2 == 1.0 && st2.nz == st.nz
        end
    end
end
