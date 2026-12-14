# Same input states, clocks, angular streaming and physical settings.
# Compare the scalar increment, independent ray sum and energy rows.
include("cloud_ledger_rows.jl")

function increment_trials(lit,root,pin,out)
    steps = [240,244,229,251]
    inputs = sort!(unique(vcat(steps.-1,steps)))
    verify_cloud_inputs(root,pin,inputs)
    tables = replay_tables(lit,root)
    mkdir(out)
    function observe(a,s,b,cfg,bc,L,info,ledger)
        (;old,t,u,delta,ray,temporal) = interval_terms(a,s,b,cfg,bc,L)
        for k in 1:b.nz
            V = old.dV[k]
            high = b.E[1,k]-a.E[1,k]
            low = ir_tail(b,k)-ir_tail(a,k)
            row = (;info.step,substep=b.step-info.step+1,k,dt=b.dt,
                   spacing=V*eps(b.E[1,k]),high=V*high,low=V*low,change=V*(high+low),
                   angular=ray[k],tr=t.continuum[1,k],bdf=u.continuum[1,k],
                   tr_storage=t.stored[1,k],bdf_storage=u.stored[1,k])
            all(isfinite,values(row)) || error("Nonfinite IR row")
            Experiment.append_row(joinpath(out,"ir.csv"),row)
        end
        row = (;info.step,substep=b.step-info.step+1,dt=b.dt,ledger.flux_work,ledger.imbalance,
               temporal,drad=delta(:E_rad),u1=b.u[2],u13=b.u[14],T=b.T[1],rho=b.rho[1])
        Experiment.append_row(joinpath(out,"energy.csv"),row)
    end
    for step in steps
        dir = joinpath(out,string(step))
        refine_cloud_step(tables,root,dir,step,[1];sensitivity_limit=8,observe)
        endpoint,cfg = load_checkpoint(joinpath(dir,"bins-1.h5"))
        hasproperty(endpoint,:ir_lo) && iszero(endpoint.ir_lo) && error("Empty precision record")
    end
    verify_cloud_inputs(root,pin,inputs)
end

if abspath(PROGRAM_FILE)==(@__FILE__)
    increment_trials(ARGS...)
end
