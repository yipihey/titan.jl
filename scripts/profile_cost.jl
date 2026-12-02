# C2 cost profile.  julia -t 4 --project=. scripts/profile_cost.jl [checkpoint.h5]
# Times residual!, jv_ad!, assemble_band! (preconditioner), factorize!, and breaks them down by source
# file (inclusive stack-sample fractions via the sampling profiler; no src instrumentation).
using Printf, Profile
using Titan, Titan.Constants, Titan.Config, Titan.State, Titan.IO, Titan.Residuals
using Titan.NewtonKrylov, Titan.Trbdf2, Titan.BlockSolver
include(joinpath(@__DIR__, "..", "benchmarks", "abn02_popiii.jl"))

prob = build_abn02_state(; nz = 100, include_dm = true, include_convection = true, include_h2_ali = true,
    include_nucnet = true, include_neutrinos = true, integrator = :trbdf2, dt_init = 2.0e6,
    dt_max = 1.0e13, newton_tol = 1e-6, dterr_rtol = 0.03)
st, cfg, bc = prob.st, prob.cfg, prob.bc
if length(ARGS) >= 1
    st, _ = load_checkpoint(ARGS[1])
end
@printf("STATE step=%d t=%.4e rho_c=%.3e T_c=%.1f\n", st.step, st.time, st.rho[1], st.T[1])
L = EqLayout(cfg)
nk = NKWorkspace(L.neqn, st.nz + 1; max_gmres = 40)
dt = 2.0e6; θ = 1.0
old = build_old_stage(st, cfg)
sc = Residuals.compute_scales(st, cfg)
pre = Residuals.precomp_nuc_eos(st, old, cfg, θ)
n = nk.n
R = zeros(n); δ0 = zeros(n); v = randn(n) .* 1e-3; Jv = zeros(n)
tm(f, N) = (f(); minimum(@elapsed(f()) for _ in 1:N))   # warm + min of N
println("--- timings (ms) ---")
t_res = tm(() -> Residuals.residual!(R, δ0, st, old, sc, cfg, bc, L, dt, θ; eos_nuc_pre = pre), 5)
@printf("residual! (Float64)         %9.2f ms\n", 1e3 * t_res)
t_jv = tm(() -> NewtonKrylov.jv_ad!(Jv, v, st, old, sc, cfg, bc, L, dt, θ; eos_nuc_pre = pre), 5)
@printf("jv_ad! (1 partial)          %9.2f ms\n", 1e3 * t_jv)
t_pre = tm(() -> Residuals.precomp_nuc_eos(st, old, cfg, θ), 3)
@printf("precomp_nuc_eos             %9.2f ms\n", 1e3 * t_pre)
t_as = tm(() -> NewtonKrylov.assemble_band!(nk, st, old, sc, cfg, bc, L, dt, θ; eos_nuc_pre = pre), 2)
@printf("assemble_band! (precond)    %9.2f ms  (%d chunks x 5 colors = %d dual residuals)\n", 1e3 * t_as,
        cld(L.neqn, 8), 5 * cld(L.neqn, 8))
t_fa = tm(() -> BlockSolver.factorize!(nk.penta, nk.E), 3)
@printf("factorize! (penta LU)       %9.2f ms\n", 1e3 * t_fa)
w = randn(n); x = zeros(n)
t_so = tm(() -> BlockSolver.solve!(x, nk.penta, w), 5)
@printf("solve! (precond apply)      %9.2f ms\n", 1e3 * t_so)
@printf("GMRES iter ~ jv + solve     %9.2f ms ; Newton iter ~ pre+assemble+factorize+k*(jv+solve)\n", 1e3 * (t_jv + t_so))

function prof(f, N, label)
    f(); Profile.clear(); Profile.init(n = 10^7, delay = 0.002)
    @profile for _ in 1:N; f(); end
    data, lid = Profile.retrieve()
    incl = Dict{String,Int}(); excl = Dict{String,Int}(); funcs = Dict{String,Int}(); tot = 0
    stack = UInt[]
    flush_stack() = begin
        # keep only samples of the worker thread running Residuals.jl (drops idle/GC threads)
        fl = String[]; fn = String[]
        for ip in stack, fr in get(lid, ip, [])
            m = match(r"src/(.*)$", String(fr.file))
            m === nothing || push!(fl, m.captures[1]); push!(fn, string(fr.func))
        end
        if any(==("hydro/Residuals.jl"), fl)
            tot += 1
            for x in unique(fl); incl[x] = get(incl, x, 0) + 1; end
            for x in unique(fn); funcs[x] = get(funcs, x, 0) + 1; end
            # innermost (leaf-most) src file that is not generic AD plumbing
            ex = nothing
            for x in fl   # stack order: leaf first
                (endswith(x, "dual.jl") || endswith(x, "partials.jl") || endswith(x, "jacobian.jl") ||
                 endswith(x, "apiutils.jl") || endswith(x, "gc-stock.c") || endswith(x, "julia.h")) && continue
                ex = x; break
            end
            ex === nothing && (ex = "(AD/GC plumbing only)")
            excl[ex] = get(excl, ex, 0) + 1
        end
        empty!(stack)
    end
    for ip in data
        ip == 0 ? flush_stack() : push!(stack, ip)
    end
    println("--- $label: $tot worker samples; inclusive % by src file ---")
    for (x, c) in sort(collect(incl); by = z -> -z[2])[1:min(14, length(incl))]
        @printf("  %5.1f%%  %s\n", 100c / tot, x)
    end
    println("--- $label: exclusive (leaf-most non-AD src file) % ---")
    for (x, c) in sort(collect(excl); by = z -> -z[2])[1:min(12, length(excl))]
        @printf("  %5.1f%%  %s\n", 100c / tot, x)
    end
    println("--- $label: top functions (inclusive) ---")
    for (x, c) in sort(collect(funcs); by = z -> -z[2])[1:min(40, length(funcs))]
        @printf("  %5.1f%%  %s\n", 100c / tot, x)
    end
end
prof(() -> Residuals.residual!(R, δ0, st, old, sc, cfg, bc, L, dt, θ; eos_nuc_pre = pre), 60, "residual!(Float64)")
prof(() -> NewtonKrylov.jv_ad!(Jv, v, st, old, sc, cfg, bc, L, dt, θ; eos_nuc_pre = pre), 40, "jv_ad!")
prof(() -> NewtonKrylov.assemble_band!(nk, st, old, sc, cfg, bc, L, dt, θ; eos_nuc_pre = pre), 2, "assemble_band!")
println("PROFILE DONE")
