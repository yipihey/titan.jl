# snapsum.jl <rundir> : Stage-4 ablation summary of a CONVDIAG=1 run (snaps_*.jls with cd): w_max/F_c/F_tot/P_t/P maxima with zones, zones 18 and 47 at first/last snapshot
using Serialization, Printf
d = ARGS[1]; f = filter(x -> occursin(r"^snaps_", x), readdir(d))[1]; v = Any[]
open(joinpath(d, f)) do io; while !eof(io); push!(v, deserialize(io)); end; end
nz(x) = [isnan(q) ? 0.0 : q for q in x]
function mx(key)
    best = (-Inf, 0, 0)
    for s in v; haskey(s.cd, key) || hasproperty(s.cd, key) || continue
        a = nz(getproperty(s.cd, key)); i = argmax(a); a[i] > best[1] && (best = (a[i], i, s.step)); end
    best
end
println("snapshots ", length(v), " steps ", v[1].step, "..", v[end].step)
for (nm, key) in (("w_max", :tdc_w), ("Fc/Ftot", :Fconv_over_Ftot), ("Pt/P", :tdc_PtP), ("Mach_i", :mach_i))
    b = mx(key); @printf("%-8s max %.4g at zone/interface %d (step %d)\n", nm, b[1], b[2], b[3])
end
for s in (v[1], v[end]), k in (18, 47)
    c = s.cd; n = length(s.ρ)
    tau = sum(0.5 * (nz(c.kap)[j] + nz(c.kap)[j+1]) * s.ρ[j] * (s.r[j+1] - s.r[j]) for j in k:n)    # tau outward from zone k to the surface (zone centre, kappa = cd.kap)
    @printf("step %d zone %d: r %.4g Rsun, T %.4g K, rho %.4g, tau_out %.3g, w %.3g, Fc/Ftot %.3g, Pt/P %.3g, mach_i %.3g, branch %s, u %.3g km/s, Er/aT4 %.3g\n",
        s.step, k, s.r[k] / 6.957e10, s.T[k], s.ρ[k], tau, getproperty(c, :tdc_w)[k], c.Fconv_over_Ftot[k], c.tdc_PtP[k], c.mach_i[k], string(c.branch[k]), s.u[k] / 1e5, s.er[k] / (7.5657e-15 * s.T[k]^4))
end
