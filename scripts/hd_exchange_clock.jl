# Fixed H/H2 bath only. Estimate the perturbation imposed by a sudden
# reverse-rate substitution, without advancing a checkpoint.
include("graded_exchange.jl")
using Titan.Constants: D0_HD_ERG,D0_H2_ERG,K_BOLTZ
using Titan.Trbdf2: GAMMA,B_BDF,C2

function bath_step(f,target,z)
    # Solve the two linear implicit equations directly, in deviations
    # from equilibrium. The intermediate value is deliberately unbounded.
    tr = GAMMA*z/2
    mid = target+(f-target)*((1-tr)/(1+tr))
    final = target+((mid-target)+B_BDF*(mid-f))/(1+C2*z)
    exact = target+(f-target)*exp(-z)
    (;mid,final,exact)
end

function exchange_clock(T,H,H2,D,HD)
    forward = P.hd_k54(T)*H2
    reverse = P.hd_k55(T)*H
    alternative = P.hd_k54(T)*exp((D0_H2_ERG-D0_HD_ERG)/(K_BOLTZ*T))*H
    # f = HD/(D+HD) obeys df/dt = forward*(1-f) - reverse*f
    # with D+ and all other channels frozen.
    fraction = HD/(D+HD)
    original_s = inv(forward+reverse)
    trial_s = inv(forward+alternative)
    trial_target = forward*trial_s
    original_target = forward*original_s
    (;T,H,H2,fraction,original_target,trial_target,original_s,trial_s)
end

function check_clocks(lit,root,out,steps...)
    replay_tables(lit,root)
    _,cfg,_ = Experiment.restore(root;exact_runtime=true)
    cfg.microphysics.include_deuterium && !ispath(out) || error("Expected D network and new file")
    for arg in steps
        step = parse(Int,arg)
        (st,c),(next,b) = (load_checkpoint(joinpath(root,"ck",@sprintf("ck_%09d.h5",k))) for k in (step-1,step))
        c==b==cfg && st.step==step-1 && next.step==step && st.dt_next==next.dt ||
            error("Need the original free interval")
        function probe(k)
            (;T,d) = reference_composition(st,cfg,k)
            x = exchange_clock(T,d.nH,d.nH2,d.nD,d.nHD)
            ratio = next.dt/x.trial_s
            result = bath_step(x.fraction,x.trial_target,ratio)
            floor = bath_step(x.fraction,x.trial_target,cfg.solver.dt_min/x.trial_s)
            (;step,k,x...,dt=next.dt,ratio,result...,dt_min=cfg.solver.dt_min,
              min_mid=floor.mid,min_final=floor.final,min_exact=floor.exact)
        end
        rows = probe.(1:st.nz)
        peak = argmax(x->abs(x.trial_target-x.original_target),rows)
        for r in unique([first(rows),peak])
            Experiment.append_row(out,r)
        end
    end
end

abspath(PROGRAM_FILE)==(@__FILE__) && check_clocks(ARGS...)
