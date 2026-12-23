# Replay one archived shell through both stages and test the scalar
# H₂ increment against the held gas and radiation equations.
include("graded_increment.jl")
include("graded_held.jl")

function shell_energy(lit,root,out,step,shell,bins...)
    k = parse(Int,shell)
    function observe(before,stage,st,cfg,bc,L,info,lines,res,ledger)
        1<k<st.nz && cfg.mesh.mode==:eulerian || error("Expected interior Eulerian cell")
        old = build_old_stage(before,cfg)
        history = combine_bdf2_old(before,stage,cfg;bc,old_n=old)
        h1,h2 = GAMMA*info.dt_used,C2*info.dt_used
        a = only(capture_stage(stage,old,cfg,bc,L,h1,0.5,k:k))
        b = only(capture_stage(st,history,cfg,bc,L,h2,1.,k:k))
        m0,x0 = old.dm[k],before.x_chem[I_H2,k]
        id = (;info.step,info.bins,info.bin,shell=k,dt=info.dt_used)
        reference = conditional(a,b,m0,x0,256)
        low = conditional(a,b,m0,x0,128)
        (reference.tr_q,reference.end_q)==(low.tr_q,low.end_q) || error("Unresolved source")
        approx = linear_pair(a,b,m0,x0,1.)
        weight = (1+B_BDF)*h1
        adv = (weight*(a.adv-x0*a.dm)+h2*(b.adv-x0*b.dm))/b.g
        mix = (weight*a.mix+h2*b.mix)/b.g
        raw = (weight*a.chem+h2*b.chem)/b.g
        Experiment.append_row(joinpath(out,"inventory.csv"),
            (;id...,m0,m1=b.g,x0,xg=a.x,x1=b.x,adv,mix,raw,linear=approx.chem_x,reference...))
        mid,final = copy(stage),copy(st)
        mid.x_chem[I_H2,k] += approx.tr_delta
        final.x_chem[I_H2,k] += approx.end_delta
        updated = combine_bdf2_old(before,mid,cfg;bc,old_n=old)
        for (θ,h,base,trial,prev,changed,expected) in
            ((0.5,h1,stage,mid,old,old,lines.midpoint_rows),
             (1.,h2,st,final,history,updated,lines.endpoint_rows))
            saved,field = held[θ]
            saved==expected || error("Wrong held field")
            ref = inspect_stage(base,prev,cfg,bc,L,h,θ,field)
            ref.rows==expected && ref.closed || error("Original residual did not reproduce")
            test = inspect_stage(trial,changed,cfg,bc,L,h,θ,field)
            for (name,s,state) in (("original",ref,base),("linear",test,trial))
                peak,index = findmax(r->abs(r.gas_erg)/r.scale,s.data)
                row = (;id...,theta=θ,h,name,s.closed,peak,index,tol=cfg.solver.newton_tol,
                       xH2=state.x_chem[I_H2,k],s.data[k]...)
                Experiment.append_row(joinpath(out,"energy.csv"),row)
            end
        end
    end
    refine_cloud_step(replay_tables(lit,root),root,out,parse(Int,step),parse.(Int,collect(bins));observe)
end

abspath(PROGRAM_FILE)==(@__FILE__) && shell_energy(ARGS...)
