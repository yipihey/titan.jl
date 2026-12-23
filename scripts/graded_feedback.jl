# Re-evaluate the original held-radiation residual at each accepted
# stage, then change only H2 and HD in disposable copies of that stage.
include("graded_molecules.jl")
include("graded_held.jl")

function audit_feedback(lit,root,out,step,bins...)
    function observe(before,stage,st,cfg,bc,L,info,lines,res,ledger)
        n = st.nz==101 ? 1 : st.nz==137 ? 2 : error("Unknown grid")
        old = build_old_stage(before,cfg)
        bdf = combine_bdf2_old(before,stage,cfg;bc,old_n=old)
        tr_h,end_h = GAMMA*info.dt_used,C2*info.dt_used
        a = paired_stage(stage,old,cfg,bc,L,tr_h,0.5,1:n)
        b = paired_stage(st,bdf,cfg,bc,L,end_h,1.,1:n)
        mid,final = copy(stage),copy(st)
        for k in 1:n
            inds = [I_H2,P.I_HD]
            x0 = before.x_chem[inds,k]
            setprecision(BigFloat,256) do
                m = BigFloat(old.dm[k])*x0
                f = solve_pair(a[k],m,BigFloat.(x0),BigFloat,1.)
                mg = a[k].g*f.x
                l = solve_pair(b[k],mg+B_BDF*(mg-m),BigFloat.(x0),BigFloat,1.)
                mid.x_chem[inds,k] .= f.x
                final.x_chem[inds,k] .= l.x
            end
        end
        newbdf = combine_bdf2_old(before,mid,cfg;bc,old_n=old)
        mid_rad,final_rad = copy(mid),copy(final)
        for (θ,h,base,trial,history,updated,expected) in
            ((0.5,tr_h,stage,mid,old,old,lines.midpoint_rows),
             (1.,end_h,st,final,bdf,newbdf,lines.endpoint_rows))
            saved,field = held[θ]
            saved==expected || error("Incorrect held field")
            ref = inspect_stage(base,history,cfg,bc,L,h,θ,field)
            ref.rows==expected && ref.closed || error("Accepted equations did not reproduce")
            test = inspect_stage(trial,updated,cfg,bc,L,h,θ,field)
            rad = θ==0.5 ? mid_rad : final_rad
            hist = θ==0.5 ? old : combine_bdf2_old(before,mid_rad,cfg;bc,old_n=old)
            start = inspect_stage(rad,hist,cfg,bc,L,h,θ,field)
            outcome = correct_stage!(rad,hist,cfg,bc,L,h,θ,field,start,expected)
            corrected = inspect_stage(rad,hist,cfg,bc,L,h,θ,field)
            for (name,record,state) in (("original",ref,base),("adjusted",test,trial),
                                        ("radiation",corrected,rad))
                peak = maximum(r->abs(r.gas_erg)/r.scale,record.data)
                for k in 1:n
                    row = (;st.nz,info.step,info.bins,info.bin,theta=θ,h,name,outcome,record.closed,
                           peak,tol=cfg.solver.newton_tol,xH2=state.x_chem[I_H2,k],
                           xHD=state.x_chem[P.I_HD,k],record.data[k]...)
                    Experiment.append_row(joinpath(out,"feedback.csv"),row)
                end
            end
        end
    end
    refine_cloud_step(replay_tables(lit,root),root,out,parse(Int,step),parse.(Int,collect(bins));observe)
end

abspath(PROGRAM_FILE)==(@__FILE__) && audit_feedback(ARGS...)
