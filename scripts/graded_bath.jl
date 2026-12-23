# Save the inputs needed to reconstruct the four H/D stage equations.
include("graded_precision.jl")

function bath_stage(out,info,shells,st,old,cfg,bc,L,h,θ)
    empty!(inputs)
    s = _line_snapshot(st,old,cfg,bc,L,h,θ,nothing)
    w = _resid_ws(Float64,st.nz,L.ng,L.ns,st.nnuc)
    w.dmθ==s[:dm] && w.xθ==s[:h2_x] || error("Stale workspace")
    indices = (P.I_HP,P.I_H2,P.I_DP,P.I_HD)
    terms = [tracer_terms(w,st,L,s[:residual],shells,j) for j in indices]
    for k in shells
        a = inputs[(w.dθ[k],w.Tθ[k])]
        a.include_D && a.par.h2_spectrum===:racppk || error("Unexpected chemistry")
        a.pt.edges_ev==P.DEFAULT_PHOTO_MG6.edges_ev || error("Unexpected bands")
        ne_I = a.hi.active ? a.hi.ne_I : 0.
        for (i,j) in enumerate(indices)
            t = terms[i][k]
            row = (;st.nz,info.step,info.bins,info.bin,k,theta=θ,j,h,mass=t.g,eval_mass=w.dmθ[k],
                old_mass=old.dm[k],old_x=old.x_chem[j,k],flux=t.adv+t.mix,x=st.x_chem[j,k],
                stage_x=w.xθ[j,k],dx=w.dx_dt[j,k],a.rho,a.T,a.X,a.Y,a.d_over_h,
                a.hep,a.hepp,ne_I,a.N_H2_col,a.atom...,
                E1=a.E[1],E2=a.E[2],E3=a.E[3],E4=a.E[4],E5=a.E[5],E6=a.E[6],
                b1=a.b[1],b2=a.b[2],b3=a.b[3],b4=a.b[4],b5=a.b[5],b6=a.b[6])
            Experiment.append_row(joinpath(out,"bath.csv"),row)
        end
    end
end

function replay_bath(lit,root,out,step,bins...)
    function observe(before,stage,st,cfg,bc,L,info,lines,res,ledger)
        shells = st.nz==101 ? (1:1) : st.nz==137 ? (1:2) : error("Unknown grid")
        old = build_old_stage(before,cfg)
        bdf = combine_bdf2_old(before,stage,cfg;bc,old_n=old)
        bath_stage(out,info,shells,stage,old,cfg,bc,L,GAMMA*info.dt_used,0.5)
        bath_stage(out,info,shells,st,bdf,cfg,bc,L,C2*info.dt_used,1.)
    end
    refine_cloud_step(replay_tables(lit,root),root,out,parse(Int,step),parse.(Int,collect(bins));observe)
end

abspath(PROGRAM_FILE)==(@__FILE__) && replay_bath(ARGS...)
