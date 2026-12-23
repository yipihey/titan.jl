# Re-evaluate the original held-radiation residual at each accepted
# stage, then change only H2 and HD in disposable copies of that stage.
include("graded_molecules.jl")
import Titan.Trbdf2: _line_snapshot, _with_lines, _held_gas_closed, _correct_thermal_groups!
using Titan.NewtonKrylov: StepCheck
using Titan.Residuals: idx_x, idx_E

# Keep the field used for the last Newton solve. The subsequent transfer
# refreshes the luminosity and cannot reconstruct this field exactly.
const held = Dict{Float64,Any}()
function _line_snapshot(st,old,cfg,bc,L,h,θ::Float64,grid)
    s = invoke(_line_snapshot,Tuple{Vararg{Any,8}},st,old,cfg,bc,L,h,θ,grid)
    if old.lines !== nothing
        held[θ] = (s[:residual],old.lines.field)
    end
    s
end

# Preserve the final check and mask for each held-field solve. The solver
# reuses this scratch at the next stage, so copy before returning.
const checks = Dict{Float64,Any}()
function _correct_thermal_groups!(st,old,nk::NKWorkspace,cfg,bc,L,h,θ,s,status,c::StepCheck)
    original = Tuple{Any,Any,Any,Any,Any,Any,Any,Any,Any,Any,StepCheck}
    result = invoke(_correct_thermal_groups!,original,st,old,nk,cfg,bc,L,h,θ,s,status,c)
    after,last = isnothing(result) ? (s,status) : result
    held[θ] = (after[:residual],old.lines.field)
    checks[θ] = (;rows=after[:residual],check=deepcopy(c),mask=copy(nk.floor_mask),last)
    result
end

function correct_stage!(st,old,cfg,bc,L,h,θ,field,s,expected)
    s.closed && return "already_closed"
    guard = get(checks,θ,nothing)
    (isnothing(guard) || guard.rows!==expected) && return "missing_check"
    scratch = (;floor_mask=guard.mask,R_try=similar(guard.rows))
    # Candidate snapshots must not replace the archived stage in a
    # later comparison using a different finite-difference stencil.
    saved = held[θ]
    result = try
        _correct_thermal_groups!(st,_with_lines(old,field,st.nz),scratch,
            cfg,bc,L,h,θ,s.snapshot,guard.last,guard.check)
    finally
        held[θ] = saved
    end
    isnothing(result) ? "rejected" : "corrected"
end

function inspect_stage(st,old,cfg,bc,L,h,θ,field)
    with_lines = _with_lines(old,field,st.nz)
    s = invoke(_line_snapshot,Tuple{Vararg{Any,8}},st,with_lines,cfg,bc,L,h,θ,nothing)
    rows = s[:residual]
    closed = _held_gas_closed(s,L,h,cfg.solver.newton_tol)
    data = map(1:st.nz) do k
        off = (k-1)*L.neqn
        rad = sum(rows[off+idx_E(L,g)] for g in 1:L.ng)
        gas = rows[off+L.it]-(s[:rad_therm][k] ? rad : 0.)
        scale = s[:dm][k]*s[:cs][k]^2
        dx(i) = rows[off+idx_x(L,i)]*h/s[:dm][k]
        (;k,gas_erg=gas*h,continuum_erg=rad*h,scale,thermal=s[:rad_therm][k],
          Hp=dx(P.I_HP),HeP=dx(P.I_HEP),HePP=dx(P.I_HEPP),Dp=dx(P.I_DP),
          H2=dx(I_H2),HD=dx(P.I_HD))
    end
    (;data,rows,closed,snapshot=s)
end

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
