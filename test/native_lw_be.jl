# Independent backward Euler step refinement. Only the starting guess for
# Newton changes. Check the complete LW block again on the converged state.
include("native_lw_guess.jl")
include("../scripts/verified_cloud.jl")

const destination=Ref("")
const solve_id=Ref(0)
const refine=Ref(false)

function predict(st,old,cfg,bc,L,dt,theta,grid)
    @assert theta==1 && cfg.radiation.edges_ev[2:3]==[11.2,13.58993546844375]
    id=solve_id[]+=1
    x=(;st=copy(st),old,grid,dt,theta)
    if id==1
        a=formal_guess(st,x,cfg,bc,L,"original")
        x.st.E[3,:].=a.E
        x.st.F[3,:].=a.F
    end
    out=mkdir(joinpath(destination[],"start-$id"))
    initial=lw_probe(x,cfg,bc,id,out,cfg.solver.newton_max_iter,Val(:response))
    initial.entry.status==:resolved || error("Unresolved initial LW field")
    st.E[3,:].=initial.st.E[3,:]
    st.F[3,:].=initial.st.F[3,:]
end

function verify_endpoint(st,old,cfg,bc,dt,theta,grid,iteration)
    id=solve_id[]
    x=(;st,old,grid,dt,theta)
    dir=destination[]
    out=mkdir(joinpath(dir,"end-$id"))
    limit=refine[] ? cfg.solver.newton_max_iter : 0
    checked=lw_probe(x,cfg,bc,id,out,limit,Val(:response))
    !refine[] && return true
    checked.entry.status==:resolved || error("Unresolved LW endpoint")
    checked.entry.iter==0 && return true
    # A corrected field can only seed the next fully coupled solve.
    mv(out,joinpath(dir,"correct-$id-$iteration"))
    st.E[3,:].=checked.st.E[3,:]
    st.F[3,:].=checked.st.F[3,:]
    false
end

function setup(root)
    install_formal_guess()
    file,stage=stage_source(root)
    before="result = newton_solve!(st,coupled,"
    after="if small && !predicted"
    @assert count(before,stage)==count(after,stage)==1
    code=replace(stage,
        before=>"iteration==1 && Main.predict(st,coupled,cfg,bc,L,dt,θ,u_grid_prescribed)\n        "*before,
        after=>after*"""

            if !Main.verify_endpoint(st,coupled,cfg,bc,dt,θ,u_grid_prescribed,iteration)
                previous = nothing
                continue
            end""")
    Base.include_string(Titan.Trbdf2,code,file)
end

function trial(root,lit,out,parts)
    parts=parse(Int,parts)
    @assert parts>0 && Threads.nthreads()==BLAS.get_num_threads()==1
    pin=joinpath(dirname(root),"retry134.sha256")
    verify_cloud_inputs(root,pin,133,134)
    _,base,bc=Experiment.restore(root;exact_runtime=true)
    s=archived_cloud_state(root,base,133)
    d=Titan.Config.config_to_dict(base)
    d["solver"]["integrator"]="be"
    cfg=Titan.Config.config_from_dict(d)
    tables=Experiment.H2Inputs.load(lit)
    Experiment.CIAInputs.prepare(lit,cfg,tables)
    lines=Experiment.H2Coupling(tables,s.nz)
    prob=(;st=s,cfg,bc)
    destination[]=mkdir(out)
    mkdir(joinpath(out,"ck"))
    Experiment.initialize(out,prob)
    Experiment.run(out,prob,parts,5400.,1,1,3.15576e14;lines,dt_cap=s.dt_next/parts)
    @assert solve_id[]==parts
    verify_cloud_inputs(root,pin,133,134)
end

if abspath(PROGRAM_FILE)==@__FILE__
    if first(ARGS)=="--refine"
        popfirst!(ARGS)
        refine[]=true
    end
    setup(ARGS[1])
    Base.invokelatest(trial,ARGS...)
end
