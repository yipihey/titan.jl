# Observe the unmodified proposal and its retry in a private replay process.
include("../scripts/refine_cloud_step.jl")
include("../scripts/verified_cloud.jl")
include("../scripts/cloud_window_steps.jl")
include("../scripts/cloud_gas_rows.jl")
include("newton_rows.jl")
using LinearAlgebra: BLAS
using Titan.Residuals: idx_E, idx_F

const closures=NamedTuple[]

function gas_rows(s,L,dt,tol,phase;call=calls[])
    function measure(k)
        off=(k-1)*L.neqn
        energy=s[:dm][k]*s[:cs][k]^2
        groups=ntuple(g->s[:residual][off+idx_E(L,g)],L.ng)
        temperature=s[:residual][off+L.it]
        combined=s[:rad_therm][k]
        gas=combined ? temperature-sum(groups) : temperature
        ratio=abs(gas)*dt/(tol*energy)
        (;k,ratio,combined,energy,gas,temperature,(Symbol("E",g)=>groups[g] for g in 1:L.ng)...)
    end
    peak=argmax(x->x.ratio,measure.(eachindex(s[:dm])))
    ok=Titan.Trbdf2._held_gas_closed(s,L,dt,tol)
    @assert (peak.ratio<=1)==ok
    push!(closures,(;call,phase,dt,tol,ok,peak...))
    ok
end

function install_checks(;response=false,refresh="",observe_trials=false,
                        coupling_hash="e1fee1f7f52f0a9cf920f9f96a8f70d14a880790b666033e72b5028600eee721")
    for (path,name,arguments,hash,source,phase) in (
        ("H2Coupling","_solve_stage!","lines::H2Coupling",
         coupling_hash,"sink,L,dt,cfg.solver.newton_tol","held"),
        ("ThermalClosure","_check_thermal_trial!","",
         "c76f263f433caaa444891b3e95f785dc12573d49e8ba7ceb09fabd251ce02ca6","after,L,dt,tol","trial"))
        if (response || !isempty(refresh) || observe_trials) && phase=="trial"
            install_response(;save=response)
            continue
        end
        file,src=pinned_method(joinpath(pkgdir(Titan),"src/solver/$path.jl"),name;
                               arguments,supported=(hash,))
        marker="_held_gas_closed($source)"
        @assert count(marker,src)==1
        if !isempty(refresh)
            anchor="first_thermal = balance.first_thermal"
            @assert count(anchor,src)==1
            src=replace(src,anchor=>refresh*"\n        "*anchor)
        end
        Base.include_string(Titan.Trbdf2,replace(src,marker=>"Main.gas_rows($source,:$phase)"),file)
    end
end

# Save the local correction inputs, including the held radiation field.
# Evaluate the alternative diagonal only after the coupled solve finishes.
const proposals=NamedTuple[]

function save_input(snapshot,trial,L,dt,theta,before,mask,tol,dmax,include_ir)
    push!(proposals,(;call=calls[],snapshot=deepcopy(snapshot),state=copy(trial),L,dt,theta,
                     rows=copy(before[:residual]),mask=copy(mask),tol,dmax,include_ir))
end

function install_response(;save=true)
    file,src=pinned_method(joinpath(pkgdir(Titan),"src/solver/ThermalClosure.jl"),"_thermal_candidate!";
        supported=("4fc75b1b5e6dcc56d3b0310992996686e80e66694c87c3f85ad1d77c000a8283",))
    marker="_held_gas_closed(sink,L,dt,tol)"
    @assert count(marker,src)==count("change = 0.0",src)==1
    record=save ? "Main.save_input(snapshot,trial,L,dt,θ,before,mask,tol,dmax,include_ir)" : ""
    Base.include_string(Titan.Trbdf2,replace(src,
        "change = 0.0"=>record*"\n    change = 0.0",
        marker=>"Main.gas_rows(sink,L,dt,tol,pass==1 ? :trial : :second)"),file)
end

function compare_response(out)
    for p in proposals
        before=p.snapshot(p.state)
        @assert before[:residual]==p.rows
        room=p.tol-p.dmax
        for (phase,slope) in ((:frozen,nothing),(:line,before[:line_slope]))
            trial=copy(p.state)
            change=Titan.Trbdf2._thermal_proposal!(trial,p.L,p.dt,p.theta,p.rows,before[:dm],
                before[:cs],before[:kap_E],before[:rad_therm],p.mask,p.tol,room;
                include_ir=p.include_ir,line_slope=slope)
            after=p.snapshot(trial)
            @assert after[:rad_therm]==before[:rad_therm]
            gas_rows(after,p.L,p.dt,p.tol,phase;call=p.call)
            Experiment.append_row(joinpath(out,"response.csv"),
                (;p.call,p.theta,p.include_ir,phase,room,change))
        end
    end
end

function band_rows(nk,L,dt,theta,it,scale,w,trueres,reuse)
    start_row(nk,L,dt,theta,it,scale,w,trueres,reuse)
    @assert L.ng==6
    # Last block stores the outer face. Last zone energy lives one block earlier.
    n=length(scale)÷L.neqn-1
    function row(k,j)
        i=(k-1)*L.neqn+j
        abs(nk.R0[i])/(scale[i]>0 ? scale[i] : 1.)*w[i]
    end
    function band(g)
        energy=idx_E(L,g)
        flux=idx_F(L,g)
        max(maximum(k->row(k,energy),1:n),maximum(k->row(k,flux),1:n+1))
    end
    starts[end]=(;starts[end]...,ir=band(1),lw=band(3),outer_E_ir=row(n,idx_E(L,1)),
                 outer_F_ir=row(n+1,idx_F(L,1)),outer_E_lw=row(n,idx_E(L,3)),
                 outer_F_lw=row(n+1,idx_F(L,3)))
end

function replay_newton(lit,root,out,last,finish=nothing)
    control=isnothing(finish)
    step=parse(Int,last)
    span=control ? (step-1:step) : (step:parse(Int,finish))
    manifest=joinpath(root,"pin","prefix.sha256")
    stop,cfg,bc=verified_replay_context(root,manifest,span)
    @assert cfg.radiation.edges_ev[2:3]==[11.2,13.58993546844375]
    state=archived_cloud_state(root,cfg,first(span))
    advance_window(lit,root,mkdir(out),state,cfg,bc,[_clock(stop)],_->control;
                   record_thermal=!control)
    @assert _clock(state)==_clock(stop) && calls[]==length(endings)>0
    if control
        @assert isequal(state,stop)
    else
        compare_response(out)
    end
    verify_cloud_inputs(root,manifest,span)
    for (name,table) in (("residuals",starts),("returns",endings),("closures",closures)), row in table
        Experiment.append_row(joinpath(out,name*".csv"),row)
    end
end

function install_newton(;kwargs...)
    @assert BLAS.get_num_threads()==Threads.nthreads()==1
    file,body=pinned_method(joinpath(pkgdir(Titan),"src/solver/NewtonKrylov.jl"),"newton_solve!";
        supported=("466c42830a419370b1b5ddf352e0240889c6231e0deb300011c2aad62addeecb",))
    Base.include_string(Titan.NewtonKrylov,trace(body;observer="band_rows"),file)
    install_checks(;kwargs...)
end

if abspath(PROGRAM_FILE)==@__FILE__
    response=first(ARGS)=="--response"
    response && popfirst!(ARGS)
    @assert length(ARGS)==(response ? 5 : 4)
    install_newton(;response)
    Base.invokelatest(replay_newton,ARGS...)
end
