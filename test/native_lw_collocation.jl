# Process-local fixed-grid experiment for Runs 76 and 84. The interior LW energy
# unknown at the first stage is the positive collocation value. The
# extrapolate is used only for the conserved history and error diagnostics.
include("native_lw_be.jl")

function install_midpoint(root; recouple=false)
    install_formal_guess()
    tr=Titan.Trbdf2
    function modify(mod,path,name,digest,pairs...)
        file,body=source_function(root,path,name;supported=digest isa Tuple ? digest : (digest,))
        for (a,b) in pairs
            count(a,body)==1 || error("Unexpected source in $name at $a")
            body=replace(body,a=>b)
        end
        Base.include_string(mod,body,file)
    end
    mix="θ * En[g, k] + (1.0 - θ) * old.E[g, k]"
    store="En[g,k]*dVn[k] - old.E_vol[g,k]"
    modify(Titan.Residuals,"hydro/ResidualAssembly.jl","_residual_core!",
        ("d500000c65672243c8e7ca0d2ca4631f8f73311ecd67936f67097b4397bbba66",
         "23c728bfa85f916a57c920ffa01f59a0ab90150e2bb3ae502ed56b50563b7f45"),
        mix=>"g==3 && k<nz && θ==0.5 ? En[g,k] : "*mix,
        store=>"(g==3 && k<nz && θ==0.5 ? 2 : 1) * ("*store*")")
    # Preserve the gas EOS input at the positive collocation value.
    # Only the conserved LW history uses the signed extrapolate.
    modify(tr,"solver/StageHistory.jl","combine_bdf2_old",
        "e766f1aa6a2267a5e9f1c07600cb7ca57815c2266527ebf2fdde89a98d57ad9c",
        "st_g.E[g, k] * dV_g[k]"=>
        "(g==3 && k<nz ? 2 * st_g.E[g,k]-st_n.E[g,k] : st_g.E[g,k]) * dV_g[k]")
    # Retain the native curvature and acoustic energy checks even for
    # a negative extrapolate. Reject if the offset log is out of domain.
    modify(tr,"solver/ErrorControl.jl","estimate_error",
        "bedefb4152c51647b76c2739b2e91a11be1f28a67743d8b10f8d54f33be0742b",
        "lg = log(st_g.E[g, k] + efloor)"=>"""
            extrap = g==3 && k<nz ? 2 * st_g.E[g,k]-st_n.E[g,k] : st_g.E[g,k]
            extrap + efloor > 0 || return Inf
            lg = log(extrap + efloor)""")
    coupling=("c41d0df58ea8d2d8d25b31ad9d1528ed627b749b4b416abbdc05819208de0730",
              "f080bfca4137029618db4932ac0448f2a424352206373e6a31bd80db398f60ce")
    modify(tr,"solver/H2Coupling.jl","_finish_ir!",coupling,
        "midpoint = _midpoint_defect(st,"=>"""
            diag = copy(st)
            diag.E[3,1:end-1] .= 2 .* st.E[3,1:end-1] .- old.E[3,1:end-1]
            midpoint = _midpoint_defect(diag,""")
    file,stage=source_function(root,"solver/H2Coupling.jl","_solve_stage!";
        arguments="lines::H2Coupling",supported=coupling)
    before="result = newton_solve!(st,coupled,"
    after="if small && !predicted"
    @assert count(before,stage)==count(after,stage)==1
    check = recouple ? """
            if !Main.check_moments!(st,coupled,cfg,bc,dt,θ,u_grid_prescribed,iteration)
                previous = nothing
                continue
            end
        """ : "\n Main.verify_endpoint(st,coupled,cfg,bc,dt,θ,u_grid_prescribed,iteration)"
    code=replace(stage,
        before=>"iteration==1 && Main.start_collocation(st,coupled,cfg,bc,L,dt,θ,u_grid_prescribed)\n"*before,
        after=>after*"\n"*check)
    Base.include_string(tr,code,file)
end

function start_collocation(st,old,cfg,bc,L,dt,theta,grid)
    @assert st.r==old.r && cfg.mesh.mode==:eulerian && !refine[]
    @assert cfg.radiation.edges_ev[2:3]==[11.2,13.58993546844375]
    id=solve_id[]+=1
    x=(;st=copy(st),old,grid,dt,theta)
    out=mkdir(joinpath(destination[],"start-$id"))
    a=formal_guess(st,x,cfg,bc,L,"original")
    x.st.E[3,:].=a.E
    x.st.F[3,:].=a.F
    if theta==0.5
        x.st.F[3,2:end-1].=2 .* a.F[2:end-1].-old.F[3,2:end-1]
    end
    initial=lw_probe(x,cfg,bc,id,out,cfg.solver.newton_max_iter,Val(:response))
    initial.entry.status==:resolved || error("Unresolved LW predictor")
    st.E[3,:].=initial.st.E[3,:]
    st.F[3,:].=initial.st.F[3,:]
end

function collocation_trial(root,lit,out,parts)
    n=parse(Int,parts)
    @assert n>0 && Threads.nthreads()==BLAS.get_num_threads()==1
    pin=joinpath(dirname(root),"retry134.sha256")
    verify_cloud_inputs(root,pin,133,134)
    _,cfg,bc=Experiment.restore(root;exact_runtime=true)
    s=archived_cloud_state(root,cfg,133)
    @assert cfg.solver.integrator==:trbdf2 && s.ctrl.be_fallback_left==0
    tables=Experiment.H2Inputs.load(lit)
    Experiment.CIAInputs.prepare(lit,cfg,tables)
    lines=Experiment.H2Coupling(tables,s.nz)
    prob=(;st=s,cfg,bc)
    destination[]=mkdir(out)
    mkdir(joinpath(out,"ck"))
    Experiment.initialize(out,prob)
    Experiment.run(out,prob,n,5400.,1,1,3.15576e14;lines,dt_cap=s.dt_next/n)
    @assert solve_id[]==2n
    verify_cloud_inputs(root,pin,133,134)
end

if abspath(PROGRAM_FILE)==@__FILE__
    install_midpoint(ARGS[1])
    Base.invokelatest(collocation_trial,ARGS...)
end
