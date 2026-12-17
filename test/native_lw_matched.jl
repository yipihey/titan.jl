# Independent test at a different core resolution and solver revision.
include("native_lw_collocation.jl")

# A failed equation check requires another fully coupled solve. Do not
# iterate merely because the relative update in a dark shell is large.
function check_moments!(st,old,cfg,bc,dt,theta,grid,iteration)
    id=solve_id[]
    x=(;st,old,grid,dt,theta)
    dir=destination[]
    out=mkdir(joinpath(dir,"end-$id"))
    check=lw_probe(x,cfg,bc,id,out,0,Val(:response)).entry
    if max(check.gap,check.energy,check.flux)<=cfg.solver.newton_tol &&
            check.failures==0 && check.negative==0
        return true
    end
    mv(out,joinpath(dir,"failed-$id-$iteration"))
    fix=mkdir(joinpath(dir,"update-$id-$iteration"))
    result=lw_probe(x,cfg,bc,id,fix,cfg.solver.newton_max_iter,Val(:response))
    result.entry.status==:resolved || error("Unresolved LW correction")
    st.E[3,:].=result.st.E[3,:]
    st.F[3,:].=result.st.F[3,:]
    false
end

function matched_trial(root,lit,out; split=false)
    @assert Threads.nthreads()==BLAS.get_num_threads()==1
    pin=joinpath(dirname(root),"original.sha256")
    verify_cloud_inputs(root,pin,104,106)
    _,cfg,bc=Experiment.restore(root;exact_runtime=true)
    @assert cfg.radiation.matched_ir && cfg.solver.integrator==:trbdf2
    s=archived_cloud_state(root,cfg,104)
    target=archived_cloud_state(root,cfg,106)
    @assert s.nz==86 && s.dt_next==2 * target.dt && target.dt==archived_cloud_state(root,cfg,105).dt
    @assert Titan.Trbdf2.step_clock(s.time,s.time_lo,s.dt_next,Inf)==(target.time,target.time_lo)
    tables=Experiment.H2Inputs.load(lit)
    Experiment.CIAInputs.prepare(lit,cfg,tables)
    lines=Experiment.H2Coupling(tables,s.nz)
    prob=(;st=s,cfg,bc)
    destination[]=mkdir(out)
    mkdir(joinpath(out,"ck"))
    Experiment.initialize(out,prob)
    n=split ? 2 : 1
    Experiment.run(out,prob,n,5400.,1,1,3.15576e14;lines,dt_cap=split ? target.dt : Inf)
    verify_cloud_inputs(root,pin,104,106)
    @assert solve_id[]==2n
end

if abspath(PROGRAM_FILE)==@__FILE__
    option=first(ARGS) in ("--recouple","--split") ? popfirst!(ARGS) : ""
    install_midpoint(ARGS[1];recouple=!isempty(option))
    Base.invokelatest(matched_trial,ARGS...;split=option=="--split")
end
