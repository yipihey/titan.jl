# Frozen TR-BDF2 stage responses to representable temperature changes.
# No modified state is accepted, saved, or used in the next solve.
include("refine_cloud_step.jl")
import Titan.PrimordialNet as P
using Titan.Residuals: eval_eos, state_lyman_cols
include("graded_spacing.jl")
include("graded_held.jl")

function rounding_test(lit,root,archive,out,steps...)
    tables = replay_tables(lit,root)
    mkdir(out)
    previous_interval = nothing
    function observe(before,stage,st,cfg,bc,L,info,lines,res,ledger)
        dt = info.dt_used
        old = build_old_stage(before,cfg)
        bdf = combine_bdf2_old(before,stage,cfg;bc,old_n=old)
        mid = inspect_stage(stage,old,cfg,bc,L,GAMMA*dt,0.5,held[0.5][2])
        field = held[1.][2]
        final(s) = inspect_stage(s,bdf,cfg,bc,L,C2*dt,1.,field)
        ref = final(st)
        stem = joinpath(archive,string(info.step),"$(info.bins)-$(info.bin)")
        for (name,s,rows) in (("mid",mid,lines.midpoint_rows),("end",ref,lines.endpoint_rows))
            s.closed && s.rows==rows==reinterpret(Float64,read(stem*"-$name.f64")) ||
                error("Unreproduced $name residual")
        end
        isequal(st,first(load_checkpoint(stem*"-end.h5"))) || error("Wrong state")
        cols = state_lyman_cols(st,cfg)
        shells = st.nz-9:st.nz
        probes = [energy_spacing(st,cfg,cols,k) for k in shells]
        net(s,k) = s.data[k].gas_erg+s.data[k].continuum_erg
        tr(k) = (1+B_BDF)*net(mid,k)
        tag = (;info.step,info.bins,info.bin)
        for mode in ("endpoint","combined")
            trial = copy(st)
            choices = map(shells,probes) do k,p
                r = net(ref,k)+(mode=="combined" ? tr(k) : 0.)
                offset,jump = argmin(q->abs(r+q[2]),((0,0.),(-p.nd,p.down),(p.nu,p.up)))
                trial.T[k] = nextfloat(st.T[k],offset)
                (;offset,jump)
            end
            candidate = final(trial)
            for (k,q) in zip(shells,choices)
                i = (k-1)*L.neqn
                mtr = dt*(GAMMA*(1+B_BDF))*mid.rows[i+L.id]
                mend = dt*C2*ref.rows[i+L.id]
                row = (;tag...,mode,k,tr=tr(k),baseline=net(ref,k),q...,
                    actual=net(candidate,k),mtr,mend)
                Experiment.append_row(joinpath(out,"zones.csv"),row)
            end
            outside = sum(abs(net(candidate,k)-net(ref,k)) for k in 1:first(shells)-1)
            Experiment.append_row(joinpath(out,"responses.csv"),
                (;tag...,mode,ledger.imbalance,candidate.closed,outside,
                 max_dT=maximum(abs,trial.T.-st.T)))
        end
    end
    for step in parse.(Int,collect(steps))
        folder = joinpath(out,string(step))
        refine_cloud_step(tables,root,folder,step,[1,2,4];observe,previous_interval)
        previous_interval = folder
    end
end

abspath(PROGRAM_FILE)==(@__FILE__) && rounding_test(ARGS...)
