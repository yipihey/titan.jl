# Central instantaneous terms on original checkpoints. Run from the audit tree.
include(abspath("scripts/graded_reference.jl"))

function extract(lit,root,out,start,stop)
    cfg = Titan.load_config(joinpath(root,"config.toml"))
    replay_tables(lit,cfg)
    m = cfg.microphysics
    @assert m.include_deuterium && m.include_h2_ali && cfg.mesh.mode == :eulerian
    @assert !ispath(out)
    for step in start:stop
        st,c = load_checkpoint(joinpath(root,"ck",@sprintf("ck_%09d.h5",step)))
        @assert cfg==c && st.step==step && st.r[1]==0 && st.u[1]==0
        (;rho,T,x,Y_nuc,d) = reference_composition(st,cfg,1)
        H,He1,He2 = map(col->isnothing(col) ? nothing : col[1],state_lyman_cols(st,cfg))
        p = first(eval_eos(rho,T,cfg;Y_nuc,x_chem=x,E_g=view(st.E,:,1),
            dr=st.r[2],N_col_H=H,N_col_He1=He1,N_col_He2=He2))
        b = zeros(st.ngroups)
        R.planck_group_fracs!(b,T,st.ngroups,cfg.radiation.edges_ev)
        hd,(emission,_) = R._molecular_ir(T,d,0.,st.E[1,1],b[1],false,true)
        compression = -3st.u[2]/st.r[2]
        @assert all(isfinite,(rho,T,p,hd,compression))
        Experiment.append_row(out,(;step,rho,T,xHD=x[R.I_HD],xH2=x[R.I_H2],
            pressure=p,compression,pdv=p*compression,hd,emission))
    end
end

extract(ARGS[1:3]...,parse.(Int,ARGS[4:5])...)
