# Resolve both directions of the neutral three-body pair on the original grids.
include("graded_exchange.jl")

function neutral_turn(lit,root,out,first,last)
    replay_tables(lit,root)
    latest,cfg,_ = Experiment.restore(root;exact_runtime=true)
    last<=latest.step && !ispath(out) || error("Need published steps and new output")
    for step in first:last
        path = joinpath(root,"ck",@sprintf("ck_%09d.h5",step))
        sha = Experiment.digest(path)
        st,c = load_checkpoint(path)
        c==cfg && st.step==step && sha==Experiment.digest(path) || error("Invalid input")
        n = st.nz==101 ? 1 : st.nz==137 ? 2 : error("Unknown grid")
        for k in 1:n
            (;T,d,eq,h) = neutral_inputs(st,cfg,k)
            v = Titan.MeshMotion.zone_volume(st.r[k],st.r[k+1],true)
            forward = v*h.R_3b_neu*h.nH_mol^2
            reverse = v*h.R_3b_neu*P._xexp(eq.lnK_H2,d.nH2)
            net = v*h.R_H2_3b_neu
            Experiment.append_row(out,(;st.nz,step,k,sha,T,v,d.nH,d.nH2,d.nHe,
                guard=h.nH_mol/d.nH,eq.lnK_H2,forward,reverse,net))
        end
    end
end

abspath(PROGRAM_FILE)==(@__FILE__) && neutral_turn(ARGS[1:3]...,parse.(Int,ARGS[4:end])...)
