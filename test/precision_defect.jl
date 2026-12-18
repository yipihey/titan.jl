# Replay a verified window at the exact original and refined clocks. The optional
# observer records the worst gas residual around the second pass.
const save_intermediate=first(ARGS)=="--save-tr"
save_intermediate && popfirst!(ARGS)
const chord_modes = ("--chords","--reuse-chords","--interface-chords")
if first(ARGS) in chord_modes
    include("ir_path_resolution.jl")
    include("chord_trial.jl")
    first(ARGS)=="--interface-chords" && include("ir_interface_chords.jl")
else
    include("../scripts/refine_cloud_step.jl")
    include("../scripts/verified_cloud.jl")
end
include("../scripts/cloud_window_steps.jl")
include("../scripts/cloud_gas_rows.jl")
using LinearAlgebra: BLAS
using Titan.Residuals: idx_E
const events=NamedTuple[]
const atomic_slope=first(ARGS)=="--atomic-slope"
if atomic_slope
    popfirst!(ARGS)
    include("atomic_slope.jl")
end
const probe_low=first(ARGS)=="--remainders"
const probe_material=first(ARGS)=="--components"
const probe_exchange=probe_material || first(ARGS)=="--exchange"
if probe_low || probe_exchange
    popfirst!(ARGS)
    @assert first(ARGS)=="--closure" || (first(ARGS)=="--native" && probe_exchange)
    include(probe_low ? "remainder_solve.jl" : "accepted_exchange.jl")
end

function install_stage_probe(extra)
    file,src=pinned_method(joinpath(pkgdir(Titan),"src/solver/H2Coupling.jl"),"_solve_stage!";
        arguments="lines::H2Coupling",supported=("e1fee1f7f52f0a9cf920f9f96a8f70d14a880790b666033e72b5028600eee721",))
    marker="status = _finish_ir!(status,st,old,sink,L,dt,θ)"
    @assert count(marker,src)==1
    Base.include_string(Titan.Trbdf2,replace(src,marker=>extra*"\n            "*marker),file)
end

function peak_gas(s,L,dt,tol)
    function ratio(k)
        i=(k-1)*L.neqn
        gas=s[:residual][i+L.it]
        if s[:rad_therm][k]
            gas-=sum(s[:residual][i+idx_E(L,g)] for g in 1:L.ng)
        end
        abs(gas)*dt/(tol*s[:dm][k]*s[:cs][k]^2)
    end
    findmax(ratio,eachindex(s[:dm]))
end

const second_pass_hash="884754e0e11c69137e3f7d2d53173d147f9765a61a9d49b7aaa1db60bf578637"
function observe_passes(path=joinpath(pkgdir(Titan),"src/solver/ThermalClosure.jl"))
    file,src=pinned_method(path,"_thermal_candidate!";
        supported=(second_pass_hash,))
    marker="sink = snapshot(trial)"
    @assert count(marker,src)==1
    extra="""
    previous = sink
    $marker
    if pass==2
        prev,zone=Main.peak_gas(previous,L,dt,tol)
        post,nextzone=Main.peak_gas(sink,L,dt,tol)
        push!(Main.events,(;dt,theta=θ,include_ir,prev,zone,post,nextzone,step,change))
    end
    """
    Base.include_string(Titan.Trbdf2,replace(src,marker=>extra),file)
end

function compare(lit,root,out,start,parts...;finish=start+2,chords=nothing,projection=nothing,schedule=:partition)
    stop,cfg,bc=verified_replay_context(root,joinpath(root,"pin","prefix.sha256"),start:finish)
    s=archived_cloud_state(root,cfg,start)
    if schedule==:partition
        @assert Titan.State.clock_after(_clock(s)...,s.dt_next)==_clock(stop)
    end
    mkdir(out)
    if chords!==nothing
        prepare_chords(lit,s,cfg,bc,out,chords...)
    end
    Base.invokelatest(partitions,lit,root,out,start,finish,s,cfg,bc,stop,parts,projection,schedule)
end

function partitions(lit,root,out,start,finish,s,cfg,bc,stop,parts,projection,schedule)
    for p in parse.(Int,parts)
        dir=schedule==:partition ? mkdir(joinpath(out,string(p))) : out
        empty!(events)
        probe_low && empty!(audits)
        goals=if schedule==:matched
            [_clock(archived_cloud_state(root,cfg,k)) for k in start+1:finish]
        elseif schedule==:adaptive
            [_clock(stop)]
        elseif schedule==:refine
            accepted_clocks(joinpath(dirname(out),"adaptive","sequence.csv"),
                            s,[_clock(stop)],1;subdivide=p,warmup=false)
        else
            [Titan.State.clock_after(_clock(s)...,s.dt_next*i/p) for i in 1:p]
        end
        @assert last(goals)==_clock(stop)
        a=copy(s)
        observe=isnothing(projection) ? nothing : track_projection(a,projection,
            joinpath(root,@sprintf("ck/ck_%09d.h5",start)),dir)
        function record_flux(stage,state,L,lines,res,budget)
            # The intermediate state is for reconstructing material rates only.
            save_intermediate && save_checkpoint(joinpath(dir,"tr-only-$(state.step).h5"),stage,cfg)
            probe_exchange && save_probe(dir,state,lines)
            for j in eachindex(state.r)
                Experiment.append_row(joinpath(dir,"stage.csv"),
                    (;step=state.step,face=j,r=state.r[j],tr=stage.F[1,j],endpoint=state.F[1,j]))
            end
        end
        advance_window(lit,root,dir,a,cfg,bc,goals,_->false;record_thermal=true,observe_stage=record_flux,observe)
        for row in events
            Experiment.append_row(joinpath(dir,"defect.csv"),row)
        end
        if probe_low
            for row in audits
                Experiment.append_row(joinpath(dir,"remainders.csv"),row)
            end
        end
        if p==2
            # Restore a saved intermediate state with a fresh workspace
            # and no transfer cache. Require the same complete endpoint.
            middle=only(k for k in start+1:a.step-1 if
                        _clock(first(Titan.load_checkpoint(joinpath(dir,"trial-$k.h5"))))==goals[end-1])
            b,c=Titan.load_checkpoint(joinpath(dir,"trial-$middle.h5"))
            @assert c==cfg && _clock(b)==goals[end-1]
            restart=mkdir(joinpath(out,"restart"))
            resume=isnothing(projection) ? nothing : track_projection(b,joinpath(dir,"projection-$middle.h5"),
                joinpath(dir,"trial-$middle.h5"),restart)
            advance_window(lit,root,restart,b,cfg,bc,[last(goals)],_->false;
                           record_thermal=true,observe=resume)
            @assert isequal(a,b)
        end
    end
    verify_cloud_inputs(root,joinpath(root,"pin","prefix.sha256"),start:finish)
end

function verify(lit,root,second,out)
    mkdir(out)
    compare(lit,root,joinpath(out,"original"),1196,"1","2","4")
    compare(lit,second,joinpath(out,"later"),1240,"1","2")
end

@assert BLAS.get_num_threads()==Threads.nthreads()==1
if first(ARGS) in chord_modes
    mode=popfirst!(ARGS)
    reuse=mode=="--reuse-chords"
    interface=mode=="--interface-chords"
    observe_passes()
    bins=parse(Int,popfirst!(ARGS))
    shape=popfirst!(ARGS)
    @assert bins in (1,2,4,8,16,32,64) && shape in ("flat","profile")
    Base.invokelatest(compare,ARGS[1:3]...,1396,ARGS[4:end]...;finish=1397,chords=(bins,shape,reuse,interface))
    exit()
end
if first(ARGS)=="--native"
    @assert probe_exchange && !atomic_slope
    popfirst!(ARGS)
    install_stage_probe("Main.capture_exchange(st,coupled,nk,cfg,bc,L,dt,θ,sink,status)")
elseif first(ARGS)=="--closure"
    # Isolate the earlier correction from unrelated changes on its branch.
    popfirst!(ARGS)
    path=abspath(popfirst!(ARGS))
    @assert Experiment.digest(joinpath(pkgdir(Titan),"src/solver/ThermalClosure.jl"))==
        "c76f263f433caaa444891b3e95f785dc12573d49e8ba7ceb09fabd251ce02ca6"
    @assert Experiment.digest(path)==second_pass_hash
    if atomic_slope
        @assert first(ARGS) in ("--partition","--adaptive")
        install_atomic_diagonal(path)
    else
        Base.include(Titan.Trbdf2,path)
    end
    probe_low && install_stage_probe("sink,status = Main.low_solve(st,coupled,nk,cfg,bc,L,dt,θ,sink,status)")
    probe_exchange && install_stage_probe("Main.capture_exchange(st,coupled,nk,cfg,bc,L,dt,θ,sink,status)")
    first(ARGS)=="--observe" && (popfirst!(ARGS); observe_passes(path))
    @assert first(ARGS) in ("--partition","--adaptive")
elseif first(ARGS)=="--observe"
    popfirst!(ARGS)
    observe_passes()
end
if first(ARGS)=="--partition"
    let (start,finish)=parse.(Int,ARGS[5:6])
        @assert start<finish && length(ARGS)>=7
        Base.invokelatest(compare,ARGS[2:4]...,start,ARGS[7:end]...;finish)
    end
    exit()
end
if first(ARGS) in ("--interface","--interface-factor")
    factor_ir=popfirst!(ARGS)=="--interface-factor"
    include("install_ir_interface.jl")
    install_interface()
    if factor_ir
        include("ir_interface_factor.jl")
        install_factor()
        @assert first(ARGS)=="--single" && length(ARGS)>=6
        let finish=parse(Int,ARGS[5])
            Base.invokelatest(compare,ARGS[2:4]...,finish-1,ARGS[6:end]...;finish)
        end
        @assert !isempty(factor_probes)
        for row in factor_probes
            Experiment.append_row(joinpath(ARGS[4],"factors.csv"),row)
        end
        exit()
    end
end
if first(ARGS) in ("--factored","--restored")
    # These process-local methods are strictly for verification. A trial
    # checkpoint does not encode the energy convention or isotope algebra.
    include("isotope_arithmetic.jl")
    flag=popfirst!(ARGS)
    @assert first(ARGS) in ("--single","--matched","--adaptive") && basename(ARGS[4])==flag[3:end]
    install_factored()
    if flag=="--restored"
        define_reference(;install=true)
        restore_error_reference()
    end
end
if first(ARGS)=="--refine"
    # Reuse compiled code for a pair, with fresh state, solver and line cache.
    @assert length(ARGS)>=7 && iseven(length(ARGS)-7)
    start,finish=parse.(Int,ARGS[5:6])
    for i in 7:2:length(ARGS)
        bins=parse(Int,ARGS[i])
        @assert bins in (2,4)
        dir=i==7 ? ARGS[4] : ARGS[i-1]
        Base.invokelatest(compare,ARGS[2],ARGS[3],dir,start,string(bins);finish,schedule=:refine)
    end
    exit()
end
if first(ARGS) in ("--adaptive","--matched")
    @assert length(ARGS)==6
    schedule=Symbol(ARGS[1][3:end])
    start,finish=parse.(Int,ARGS[5:6])
    Base.invokelatest(compare,ARGS[2:4]...,start,"1";finish,schedule)
    exit()
end
if first(ARGS) in ("--ir-tracked","--ir-faces")
    method=popfirst!(ARGS)=="--ir-faces" ? :face_input : :prior_input
    include("ir_reference.jl")
    include("ir_projection_record.jl")
    install_recorder()
    install_reference(method;infer_prior=false)
    Base.invokelatest(compare,ARGS[2:4]...,1396,ARGS[5:end]...;finish=1397,projection=ARGS[1])
    exit()
end
if first(ARGS) in ("--ir-reference","--ir-adjacent","--ir-prior")
    method=popfirst!(ARGS)[6:end]
    @assert first(ARGS)=="--single" && basename(ARGS[4])==method
    include("ir_reference.jl")
    install_reference(Symbol(method,"_input"))
end
if first(ARGS) in ("--single","--retry-pair")
    let finish=parse(Int,ARGS[5])
        @assert length(ARGS)>=6
        span=first(ARGS)=="--single" ? 1 : 2
        Base.invokelatest(compare,ARGS[2:4]...,finish-span,ARGS[6:end]...;finish)
    end
else
    Base.invokelatest(verify,ARGS...)
end
