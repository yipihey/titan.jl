# core_track.jl <rundir> [zone=18] : (step, t-t0 [s], dt, rho, T, w, Fc/Ftot, Pt/P) of one zone over the snapshots (CONVDIAG runs)
using Serialization, Printf
d = ARGS[1]; k = length(ARGS) > 1 ? parse(Int, ARGS[2]) : 18
f = filter(x -> occursin(r"^snaps_", x), readdir(d))[1]; v = Any[]
open(joinpath(d, f)) do io; while !eof(io); push!(v, deserialize(io)); end; end
t0 = v[1].t
for s in v[1:2:end]
    @printf("step %d t %.4g s dt %.3g | zone %d rho %.4g T %.4g w %.3g Fc/Ft %.3g Pt/P %.3g\n", s.step, (s.t - t0) * (s.t > 1e6 ? 3.156e7 : 3.156e7), s.dt, k, s.ρ[k], s.T[k], s.cd.tdc_w[k], s.cd.Fconv_over_Ftot[k], s.cd.tdc_PtP[k])
end
