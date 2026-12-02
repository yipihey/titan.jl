# Which positivity check in Trbdf2.combine_bdf2_old (src/solver/Trbdf2.jl:37-) returns nothing after stage 1?
using Printf
using Titan, Titan.Constants, Titan.Config, Titan.State, Titan.IO, Titan.Residuals, Titan.NewtonKrylov, Titan.Trbdf2
using Titan.PrimordialNet
include(joinpath(@__DIR__, "..", "benchmarks", "abn02_popiii.jl"))
prob = build_abn02_state(; nz = 100, include_dm = true, include_convection = true, include_h2_ali = true,
    include_nucnet = true, include_neutrinos = true, integrator = :trbdf2, dt_init = 2.0e6,
    dt_max = 1.0e13, newton_tol = 1e-6, dterr_rtol = 0.03)
st, cfg, bc = prob.st, prob.cfg, prob.bc
L = EqLayout(cfg); nk = NKWorkspace(L.neqn, st.nz + 1; max_gmres = 40)
dt = 2.0e6; G = Trbdf2.GAMMA; B = Trbdf2.B_BDF
st_n = copy(st); st_g = copy(st)
old_n = build_old_stage(st_n, cfg)
st_g.r .= st_n.r .+ st_n.u .* (G * dt)
r1 = newton_solve!(st_g, old_n, nk, cfg, bc, L, G * dt, 0.5)
@printf("stage1 converged=%s niters=%d\n", r1.converged, r1.niters)
cb(a, b) = a + B * (a - b)
nz = st.nz; sph = true
nbad = Dict{String,Int}(); first = Dict{String,String}()
note(k, s) = (nbad[k] = get(nbad, k, 0) + 1; haskey(first, k) || (first[k] = s))
r_s = [cb(st_g.r[j], st_n.r[j]) for j in 1:nz+1]
for k in 1:nz
    r_s[k+1] > r_s[k] || note("r_s non-monotone", "zone $k")
    dVn = 4pi/3*(st_n.r[k+1]^3 - st_n.r[k]^3); dVg = 4pi/3*(st_g.r[k+1]^3 - st_g.r[k]^3)
    dm_s = cb(st_g.rho[k]*dVg, st_n.rho[k]*dVn)
    dm_s > 0 || note("dm_s<=0", "zone $k")
    for s in 1:st.nspecies
        dmn = st_n.rho[k]*dVn; dmg = st_g.rho[k]*dVg
        xs = cb(dmg*st_g.x_chem[s,k], dmn*st_n.x_chem[s,k]) / cb(dmg, dmn)
        (xs > 0 && xs < 1) || note("x_chem[$s] outside (0,1)", @sprintf("zone %d x_n=%.3e x_g=%.3e x_s=%.3e T=%.1f", k, st_n.x_chem[s,k], st_g.x_chem[s,k], xs, st_n.T[k]))
    end
    for i in 1:st.nnuc
        dmn = st_n.rho[k]*dVn; dmg = st_g.rho[k]*dVg
        Ys = cb(dmg*st_g.Y_nuc[i,k], dmn*st_n.Y_nuc[i,k]) / cb(dmg, dmn)
        Ys >= 0 || note("Y_nuc[$i] < 0", @sprintf("zone %d Y_n=%.3e Y_g=%.3e Y_s=%.3e", k, st_n.Y_nuc[i,k], st_g.Y_nuc[i,k], Ys))
    end
    Ts = cb(st_g.T[k], st_n.T[k]); Ts > 0 || note("T_s<=0", "zone $k")
end
for k in 1:nz
    dVn = 4pi/3*(st_n.r[k+1]^3 - st_n.r[k]^3); dVg = 4pi/3*(st_g.r[k+1]^3 - st_g.r[k]^3)
    for g in 1:st.ngroups
        Ev = cb(st_g.E[g,k]*dVg, st_n.E[g,k]*dVn)
        Ev > 0 || note("E_vol_s[g=$g] <= 0 (radiation group)", @sprintf("zone %d E_n=%.3e E_g=%.3e", k, st_n.E[g,k], st_g.E[g,k]))
    end
end
for j in 1:nz+1
    ws = cb(st_g.w[j], st_n.w[j])
    ws >= 0 || note("w_s < 0 (TDC)", @sprintf("node %d w_n=%.3e w_g=%.3e w_s=%.3e", j, st_n.w[j], st_g.w[j], ws))
end
for (k, n) in sort(collect(nbad)); println(k, ": ", n, " zones; first: ", first[k]); end
isempty(nbad) && println("no positivity violation found in replicated checks (check w_s / TDC part)")
println("combine_bdf2_old nothing? ", Trbdf2.combine_bdf2_old(st_n, st_g, cfg) === nothing)
println("DIAG DONE")
