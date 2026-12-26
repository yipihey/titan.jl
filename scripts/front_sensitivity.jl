# Probe loss of precision in net production at a saved endpoint. No evolution.
include("refine_cloud_step.jl")

function probe(lit,root,out,arg,lo,hi)
    replay_tables(lit,root)
    latest,cfg,bc = Experiment.restore(root;exact_runtime=true)
    step = parse(Int,arg)
    path = joinpath(root,"ck",@sprintf("ck_%09d.h5",step))
    sha = Experiment.digest(path)
    s,c = load_checkpoint(path)
    c==cfg && s.step==step<=latest.step && !ispath(out) || error("Invalid input or output")
    L = Experiment.check_layout(s,cfg)
    old = build_old_stage(s,cfg)
    rate(st) = _line_snapshot(st,old,cfg,bc,L,C2*s.dt,1.,nothing)
    base = rate(s)
    for k in parse(Int,lo):parse(Int,hi)
        for field in (:T,:xH2)
            function at(f)
                v = copy(s)
                a = field===:T ? v.T : view(v.x_chem,I_H2,:)
                a[k] = f(a[k])
                rate(v)[:dxH2_dt][k]
            end
            x = field===:T ? s.T[k] : s.x_chem[I_H2,k]
            y = base[:dxH2_dt][k]
            # Cube-root epsilon balances truncation and roundoff in a
            # centred derivative. Probe single-ulp changes independently.
            h = cbrt(eps())*x
            slope = (at(t->t+h)-at(t->t-h))/(2h)
            row = (;step,k,field,x,dt=s.dt,rate_s=y,prev_s=at(prevfloat),next_s=at(nextfloat),
                   slope,ulp=eps(x),nH=base[:nH_tot][k],base[:h2_sources][k]...)
            Experiment.append_row(out,row)
        end
    end
    sha==Experiment.digest(path) || error("Checkpoint changed")
end

abspath(PROGRAM_FILE)==(@__FILE__) && probe(ARGS...)
