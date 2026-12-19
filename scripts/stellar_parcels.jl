# Record the background and actual enthalpy transport on all free faces
# in benchmark 8.4. The diagnostics use the accepted state as both
# endpoints, independently of the next implicit solve.
include(joinpath(@__DIR__,"..","benchmarks","stellar_onset.jl"))
using Titan.Residuals: _resid_ws
using Titan.ExplorerFrame: explorer_frame, recorder_open, record_frame!

function record_faces(io,s,cfg,bc,L,rec)
    sink = Dict{Symbol,Any}()
    frame = explorer_frame(s,cfg;bc,L,sink)
    rec===nothing || record_frame!(rec,s,cfg;bc,L,frame)
    w = _resid_ws(Float64,s.nz,L.ng,L.ns,s.nnuc)
    w.wθ == s.w && w.rθ == s.r && w.dθ == s.rho && w.Tθ == s.T &&
        sink[:F_conv] == w.F_conv || error("Endpoint mismatch")
    for k in 1:s.nz-1
        j = k+1
        pair(v) = (v[k]+v[j])/2
        r = s.r[j]
        row = (;step=s.step,zone=k,time_s=s.time,r_cm=r,rho=pair(s.rho),T=pair(s.T),
               cp=pair(w.cp_z),delta=pair(w.del_z),g=G_NEWTON*s.m[j]/r^2,
               speed=s.w[j],ell=w.ell_if[j],a=w.a_if[j],U=w.U_if[j],sup=w.sup_if[j],
               flux=w.F_conv[j],power=4π*r^2*w.F_conv[j],
               tau=pair(w.kap_z)*pair(s.rho)*w.ell_if[j],
               dr=(s.r[j+1]-s.r[k])/2,cs=pair(w.cs_z))
        all(isfinite,values(row)) || error("Invalid face $k")
        s.step==0 && k==1 && println(io,join(keys(row),","))
        println(io,join(values(row),","))
    end
    flush(io)
end

function benchmark(io,out=nothing)
    out===nothing || !ispath(out) || error("Choose a fresh directory")
    rec = out===nothing ? nothing : recorder_open(out)
    s,cfg,bc = stellar_onset()
    L = EqLayout(cfg)
    nk = NKWorkspace(L.neqn,s.nz+1)
    record_faces(io,s,cfg,bc,L,rec)
    for step in 1:10
        advance_step!(s,nk,cfg,bc,L).ok && s.step==step || error("Failed at step $step")
        record_faces(io,s,cfg,bc,L,rec)
        @info "Accepted" step time_s=s.time max_speed=maximum(s.w)
    end
    s.time>=450 && maximum(s.w[2:30])>max(1e3,10s.w[end-5]) && minimum(s.w)>=-1.e-2 ||
        error("Stellar onset failed benchmark 8.4")
end

abspath(PROGRAM_FILE)==(@__FILE__) && benchmark(stdout,ARGS...)
