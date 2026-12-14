# Compare repeated high-work limits using the measured stage work on
# the trial trajectory. Use only as an offline comparison. A continuation
# requires an exact repeat of the last trial checkpoint, including its
# controller state, from the preceding checkpoint in a fresh process.
abspath(PROGRAM_FILE)==(@__FILE__) || error("Use a fresh Julia process")
include("cloud_density_cap.jl")
using SHA: sha256

const controller_arm = Ref(:control)
const decisions = NamedTuple[]

function growth_ceiling(dt,err,midpoint,endpoint,cauchy,rn,re,original)
    high = max(midpoint,endpoint)
    active = controller_arm[]!==:control && rn==re==0 && 0<err<0.15 && high>=16
    cap = if !active
        original
    elseif controller_arm[]===:hold
        1.
    else
        cauchy ? 0.90 : clamp(15/high,0.85,0.95)
    end
    push!(decisions,(;dt,err,midpoint,endpoint,cauchy,rn,re,original,active,cap))
    cap
end

function install_controller()
    file = joinpath(pkgdir(Titan),"src","solver","Trbdf2.jl")
    src = read(file,String)
    bytes2hex(sha256(src))=="7782985b424509e18fb6bdcc173a4928458abb74e37beb85528c386fb496537d" ||
        error("Need the Run 60 controller")
    body = join(split(src,'\n')[232:464],"\n")
    key = "if st.ctrl.dt_prev > 0.0 && dt <= 1.001 * st.ctrl.dt_prev"
    count(key,body)==1 || error("Unexpected growth limiter")
    hook = "fac_max = Main.growth_ceiling(dt,err,res1.niters,st2_it,has_cauchy,nrej_newton,nrej_err,fac_max)\n"
    Base.include_string(Titan.Trbdf2,replace(body,key=>hook*key),"growth_controller")
end

function series(lit,root,pin,out,anchor,stop,arm,prior=nothing)
    arm in (:hold,:shrink) && 1<=anchor<stop || error("Expected hold or shrink and increasing steps")
    pause_requested = prior=="--pause"
    pause_requested && (prior=nothing)
    verify_cloud_inputs(root,pin,anchor-1,stop)
    _,cfg,bc = Experiment.restore(root;exact_runtime=true)
    target = _clock(archived_cloud_state(root,cfg,stop))
    pause = anchor+2*(stop-anchor)
    mkdir(out)
    if prior===nothing
        s = archived_cloud_state(root,cfg,anchor-1)
        goals = [_clock(archived_cloud_state(root,cfg,anchor)),target]
        repeat = nothing
    else
        arm==:hold || error("Expected the fixed growth trial")
        s,c = load_checkpoint(joinpath(prior,"trial-$(pause-1).h5"))
        repeat,b = load_checkpoint(joinpath(prior,"trial-$pause.h5"))
        c==b==cfg && s.step==pause-1 && repeat.step==pause && _clock(repeat)<target ||
            error("Unexpected continuation")
        goals = [target]
        for k in anchor:pause-1
            file = "trial-$k.h5"
            cp(joinpath(prior,file),joinpath(out,file))
        end
        # The first experiment stops in the observer at the boundary,
        # before the ordinary timing/step records are appended. Rebuild
        # that step from scratch in either case.
        for file in ("decisions.csv","sequence.csv","cost.csv","radiation.csv")
            lines = readlines(joinpath(prior,file))
            length(lines)>=1+pause-anchor || error("Short prefix for $file")
            open(joinpath(out,file),"w") do io
                println(io,first(lines))
                for (k,line) in zip(anchor:pause-1,lines[2:end])
                    parse(Int,first(split(line,',')))==k || error("Incomplete prefix")
                    println(io,line)
                end
            end
        end
    end
    function begin_window(i)
        control = i==1 && prior===nothing
        controller_arm[] = control ? :control : arm
        control
    end
    function record(s,nk)
        r = only(decisions)
        r.dt==s.dt || error("Wrong accepted step")
        Experiment.append_row(joinpath(out,"decisions.csv"),(;step=s.step,r...))
        empty!(decisions)
        if repeat!==nothing && s.step==pause
            isequal(repeat,s) || error("Restart diverged before measured continuation")
            Experiment.append_row(joinpath(out,"restart.csv"),(;step=pause,exact=true))
        end
    end
    # The original twofold work budget becomes a restart check for
    # the hold experiment. The first interval still has to reproduce.
    through = pause_requested ? pause : nothing
    advance_window(lit,root,out,s,cfg,bc,goals,begin_window;observe=record,through)
    verify_cloud_inputs(root,pin,anchor-1,stop)
end

length(ARGS) in (7,8) || error("Expected TABLES RUN PIN OUT ANCHOR STOP ARM [--pause | HOLD_PREFIX]")
install_controller()
Base.invokelatest(series,ARGS[1:4]...,parse.(Int,ARGS[5:6])...,Symbol(ARGS[7]),ARGS[8:end]...)
