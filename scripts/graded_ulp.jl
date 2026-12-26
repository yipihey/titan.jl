# Offline sensitivity of the chemical source to adjacent Float64 states.
# Never evolve a perturbed state or write it back to the checkpoint.
include("refine_cloud_step.jl")
using Titan.PrimordialNet: I_HP

function probe(lit,root,out,steps...)
    replay_tables(lit,root)
    latest,cfg,bc = Experiment.restore(root;exact_runtime=true)
    !ispath(out) || error("Need new output")
    for step in parse.(Int,steps)
        step<=latest.step || error("Unpublished step")
        path = joinpath(root,"ck",@sprintf("ck_%09d.h5",step))
        sha = Experiment.digest(path)
        st,c = load_checkpoint(path)
        st.step==step && c==cfg || error("Invalid checkpoint")
        L = Experiment.check_layout(st,cfg)
        old = build_old_stage(st,cfg)
        n = st.nz==101 ? 1 : st.nz==137 ? 2 : error("Unexpected grid")
        function source()
            s = _line_snapshot(st,old,cfg,bc,L,C2*st.dt,1.,nothing)
            [s[:dm][k]*s[:dxH2_dt][k] for k in 1:n]
        end
        base = source()
        for k in 1:n
            for (field,x) in (("xH2",view(st.x_chem,I_H2,:)),
                              ("xHp",view(st.x_chem,I_HP,:)),("T",st.T))
                v = x[k]
                try
                    x[k] = prevfloat(v)
                    lower = source()[k]
                    x[k] = nextfloat(v)
                    upper = source()[k]
                    all(isfinite,(lower,base[k],upper)) || error("Nonfinite rate")
                    Experiment.append_row(out,(;st.nz,step,k,field,v,lower,base=base[k],upper,sha))
                finally
                    x[k] = v
                end
            end
        end
        base==source() && sha==Experiment.digest(path) || error("Source or checkpoint changed")
    end
end

abspath(PROGRAM_FILE)==(@__FILE__) && probe(ARGS...)
