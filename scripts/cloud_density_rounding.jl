# Offline diagonal continuity probe. Never update a checkpoint, force a
# step or reuse the hypothetical correction in the following BDF stage.
include("cloud_refined_balance.jl")

function density_probe(rho,V,gap)
    specific = -gap/V
    d = Float64(specific/rho)
    current = rho*exp(d)
    shifted = fma(rho,expm1(d),rho)
    nearest = Float64(BigFloat(rho)+specific)
    residual(x) = Float64(gap+(BigFloat(x)-rho)*V)
    (;rho,V,d,spacing_g=eps(rho)*V,initial_g=Float64(gap),
      current_g=residual(current),shifted_g=residual(shifted),nearest_g=residual(nearest),
      current_steps=(current-rho)/eps(rho),shifted_steps=(shifted-rho)/eps(rho),
      nearest_steps=(nearest-rho)/eps(rho))
end

function density_rounding(lit,root,pin,replay,out,steps)
    inputs = sort!(unique(vcat(steps.-1,steps)))
    verify_cloud_inputs(root,pin,inputs)
    laststate,cfg,bc = Experiment.restore(root)
    L = Experiment.check_layout(laststate,cfg)
    cfg.mesh.mode==:eulerian || error("Need fixed volumes")
    replay_tables(lit,cfg)
    mkdir(out)
    function checked(path)
        state,settings = load_checkpoint(path)
        settings==cfg || error("Changed settings in $path")
        state
    end
    for step in steps
        folder = joinpath(replay,string(step))
        start = archived_cloud_state(root,cfg,step-1)
        for bins in (1,2,4,8)
            a = start
            for seq in 1:bins
                stem = joinpath(folder,"bins-$bins-step-$seq")
                s,b = checked(stem*"-tr-only.h5"),checked(stem*"-end.h5")
                b.step==a.step+1 && _clock(b)==Titan.State.clock_after(_clock(a)...,b.dt) ||
                    error("Unexpected substep")
                (;old,t,u) = interval_terms(a,s,b,cfg,bc,L)
                for k in 1:b.nz
                    V = old.dV[k]
                    ga = BigFloat(s.rho[k])-a.rho[k]
                    gb = BigFloat(b.rho[k])-s.rho[k]-B_BDF*ga
                    for (stage,y,h,change,dt) in ((1,s,t,ga,GAMMA*b.dt),(2,b,u,gb,C2*b.dt))
                        gap = change*V + dt*(BigFloat(h.flux[k+1])-h.flux[k])
                        terms = density_probe(y.rho[k],V,gap)
                        all(isfinite,values(terms)) || error("Nonfinite density correction")
                        Experiment.append_row(joinpath(out,"probe.csv"),(;step,bins,seq,stage,k,terms...))
                    end
                end
                a = b
            end
            isequal(a,checked(joinpath(folder,"bins-$bins.h5"))) || error("Endpoint mismatch")
        end
    end
    verify_cloud_inputs(root,pin,inputs)
end

if abspath(PROGRAM_FILE)==(@__FILE__)
    setprecision(BigFloat,256) do
        density_rounding(ARGS[1:5]...,parse.(Int,ARGS[6:end]))
    end
end
