# Diagnose every successful Newton exit on the original Run 84 window.
# No changes to the merit function, preconditioner, or physical equations.
include("native_lw_ledger.jl")

const enforce_gas=Ref(false)

function uncombined(R,k,L,combined)
    off=(k-1)*L.neqn
    gas=R[off+L.it]
    if combined[k]
        gas-=sum(R[off+idx_E(L,g)] for g in 1:L.ng)
    end
    gas
end

function gas_exit(st,old,cfg,bc,L,dt,theta,grid,nk,sc,scale,weights,
                  it,kind,alpha,dmax,merit,cap)
    sink=Titan.Trbdf2._line_snapshot(st,old,cfg,bc,L,dt,theta,grid)
    actual=kind==:stalled ? nk.R0 : nk.R_try
    fresh=compute_scales(st,cfg;dt).rad_therm
    acoustic=sink[:dm].*sink[:cs].^2
    gas=[uncombined(sink[:residual],k,L,fresh) for k in 1:st.nz]
    seen=[uncombined(actual,k,L,sc.rad_therm) for k in 1:st.nz]
    ratio=gas.*dt./acoustic
    peak,k=findmax(abs,ratio)
    idx=(k-1)*L.neqn+L.it
    gain=scale[idx]*dt/acoustic[k]
    residual=abs(actual[idx])*weights[idx]/scale[idx]
    err=maximum(abs,(seen.-gas).*dt./acoustic)
    @assert all(>(0),acoustic) && isfinite(peak)
    accept=!enforce_gas[] || peak<=cfg.solver.newton_tol
    Experiment.append_row(joinpath(destination[],"exits.csv"),
        (;step=st.step+1,stage=solve_id[],theta,dt,it,kind,alpha,dmax,merit,cap,
          peak,k,combined=fresh[k],scale=gain,residual,err,gmres=nk.gmres_total,accept))
    accept
end

function install_gas_exit(root)
    file,body=source_function(root,"solver/NewtonKrylov.jl","newton_solve!";
        supported=("a2e0c9d4702e22afa5bc983eeca52ca800cc3e832469c12299a7e31b69c984b7",))
    stalled="return (converged = true, niters = it, dmax = min(dmax, prev_dmax)"
    progress="return (converged = true, niters = it, dmax = (qs_conv"
    @assert count(stalled,body)==count(progress,body)==1
    common="Main.gas_exit(st,old,cfg,bc,L,dt,θ,u_grid_prescribed,nk,sc_it,row_mer,"
    # Retry from the same candidate with a fresh matrix. Never declare
    # convergence if the iteration budget is exhausted on this check.
    function gate(args)
        "if !"*common*args*")\nforce_reassemble=true\ncontinue\nend\n"
    end
    text=replace(body,
        stalled=>gate("w_row,it,:stalled,0.,min(dmax,prev_dmax),trueres,max(0.5*tol,1.e-10)")*stalled,
        progress=>gate("w_fin,it,step_conv ? :step : (qs_conv ? :qs : :rescue),α_acc,dmax_acc,tr_f,tr_cap")*progress)
    Base.include_string(NK,text,file)
end

if abspath(PROGRAM_FILE)==@__FILE__
    enforce_gas[]=first(ARGS)=="--enforce"
    enforce_gas[] && popfirst!(ARGS)
    install_midpoint(ARGS[1];recouple=true)
    install_gas_exit(ARGS[1])
    Base.invokelatest(matched_trial,ARGS...;split=true)
end
