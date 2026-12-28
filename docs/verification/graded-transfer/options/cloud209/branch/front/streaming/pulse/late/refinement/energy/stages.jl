# Use the final held line source for each stage, including the thermal correction.
include(abspath("scripts/graded_front.jl"))
import Titan.PrimordialNet as P
include(abspath("scripts/graded_held.jl"))
using Titan.Residuals: _internal_storage, _group_exchange

function measure(s,prev,cfg,bc,L,h,θ,expected,k,initial;observe_ir=nothing)
    saved,field = held[θ]
    @assert saved==expected
    probe = inspect_stage(s,prev,cfg,bc,L,h,θ,field)
    @assert probe.closed && probe.rows==expected
    w = _resid_ws(Float64,s.nz,L.ng,L.ns,s.nnuc)
    row = probe.data[k]
    # Use one fixed reference specific energy for all bins of this interval.
    e0 = initial.e_int[k]
    dm = Titan.Residuals._mass_storage(s.rho[k],w.dVn[k],prev.gas[k],w.rho_lo[k])
    de = _internal_storage(s.rho[k],w.dVn[k],w.en[k],prev.gas[k],w.rho_lo[k])-e0*dm
    adv(j) = w.dmdt[j]*(w.e_face[j]-e0)
    div(v) = w.Aθ[k]*v[k]-w.Aθ[k+1]*v[k+1]
    exchange(g) = _group_exchange(w,prev,g,k,θ,cfg.radiation.compensated_exchange)*w.dmθ[k] -
                  w.Λ_line[g,k]*w.dVθ[k]
    rates = (;advection=adv(k)-adv(k+1),compression=w.pθ[k]*div(w.uθ),
             convection=div(w.F_conv),conduction=div(w.F_cond),turbulent=w.Q_gas[k],
             viscous=-w.av_heat[k],line=-probe.snapshot[:h2_loss][k]*w.dVθ[k],
             ir=exchange(1),optical=exchange(2),higher=sum(exchange,3:L.ng))
    rest = (de-row.gas_erg)/h-sum(values(rates))
    e = w.en[k]
    isnothing(observe_ir) || observe_ir(s,prev,probe,w,h,θ,exchange)
    next = build_old_stage(s,cfg)
    (;theta=θ,h,dm,de,e,e0,reloaded=next.e_int[k],m=next.dm[k],T=s.T[k],
      x=s.x_chem[I_H2,k],row.thermal,row.gas_erg,row.continuum_erg,row.scale,rates...,rest)
end

function run(lit,root,out,levels,step_arg="4916";observe_ir=nothing)
    step = parse(Int,step_arg)
    k = Dict(4916=>120,5092=>121)[step]
    tables = replay_tables(lit,root)
    start,cfg = load_checkpoint(joinpath(root,"ck","ck_"*lpad(string(step-1),9,'0')*".h5"))
    initial = build_old_stage(start,cfg)
    function observe(before,stage,st,cfg,bc,L,info,lines,res,ledger)
        old = build_old_stage(before,cfg)
        history = combine_bdf2_old(before,stage,cfg;bc,old_n=old)
        observer = isnothing(observe_ir) ? nothing : observe_ir(info,k,cfg,bc,L,out)
        for (s,p,θ,h,rows) in ((stage,old,0.5,GAMMA*info.dt_used,lines.midpoint_rows),
                               (st,history,1.,C2*info.dt_used,lines.endpoint_rows))
            a = measure(s,p,cfg,bc,L,h,θ,rows,k,initial;observe_ir=observer)
            Experiment.append_row(joinpath(out,"stages.csv"),(;info.step,info.bins,info.bin,k,a...))
        end
    end
    refine_cloud_step(tables,root,out,step,[1<<i for i in 0:parse(Int,levels)-1];observe)
end
abspath(PROGRAM_FILE)==(@__FILE__) && run(ARGS...)
