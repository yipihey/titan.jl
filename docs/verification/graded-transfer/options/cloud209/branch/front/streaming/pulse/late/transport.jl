# Instantaneous rates on accepted states, without integrating or refreshing lines.
include(abspath("scripts/graded_front.jl"))

function transport(lit,root,out)
    replay_tables(lit,root)
    (;cfg,bc) = Experiment.restore(root)
    @assert cfg.mesh.mode===:eulerian && cfg.convection.enabled
    mkdir(out)
    for (steps,k) in ((4784:4812,119),(4890:4916,120)), i in steps
        path = joinpath(root,"ck",@sprintf("ck_%09d.h5",i))
        st,c = load_checkpoint(path)
        @assert st.step==i && cfg==c
        L = Experiment.check_layout(st,cfg)
        old = build_old_stage(st,cfg;ir_snapshot=true)
        a = only(front_stage(st,old,cfg,bc,L,st.dt_next,1.,k:k))
        @assert a.g==old.dm[k] && a.g>0
        # Storage is zero by construction. Bound rounding in the three flux terms.
        gap = a.residual+a.adv+a.mix+a.chem
        @assert abs(gap)<=8eps()*sum(abs,(a.residual,a.adv,a.mix,a.chem))
        x = st.x_chem[I_H2,k]
        adv = (a.adv-x*a.dm)/a.g
        mix = a.mix/a.g
        chem = a.chem/a.g
        row = (;step=i,k,x,adv,mix,chem,total=adv+mix+chem,gap=gap/a.g,sha256=Experiment.digest(path))
        Experiment.append_row(joinpath(out,"transport.csv"),row)
    end
end
transport(ARGS...)
