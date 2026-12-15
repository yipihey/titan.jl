# Run a process-local active-set experiment on archived steps. A weak
# chemical row with a large finite correction toward the interior can
# still represent real production. Test the effect of retaining this row.
abspath(PROGRAM_FILE)==(@__FILE__) || error("Run in a separate Julia process")
include("cloud_density_cap.jl")
using SHA: sha256
using Titan.PrimordialNet: I_HEP, I_HEPP
const experiment = Ref(:control)
const released = Dict{Tuple{Int,Int},Int}()

function keep_production(s,k,d,r)
    arm = experiment[]
    if arm != :control && (arm==:all || s in (I_HEP,I_HEPP)) && isfinite(d) && d>0 && r<0
        released[(s,k)] = get(released,(s,k),0)+1
        return true
    end
    false
end

const events=NamedTuple[]
function trace_production(s,k,d,r,weight,scale,cap,site,x)
    if keep_production(s,k,d,r)
        denom=scale>0 ? scale : 1.0
        if weight*abs(r)<=cap*denom
            push!(events,(;s,k,site,x,d,r,weight,scale,cap,merit=weight*abs(r)/denom))
        end
        return true
    end
    false
end

function install_release(;trace=false)
    file = joinpath(pkgdir(Titan),"src","solver","ActiveSet.jl")
    src = read(file,String)
    bytes2hex(sha256(src))=="a353125690e4d0ec77e64c60813982ccac79b8f51c7542f09091997c737821ec" ||
        error("Expected Run 60 active set")
    for (key,d) in (("&& abs(d) > 50.0))","d"),("&& (d_bad || abs(gd) > 50.0)))","gd"))
        count(key,src)==1 || error("Unexpected mask")
        site = d=="d" ? :krylov : :predictor
        hook = trace ? "Main.trace_production(s,k,$d,nk.R0[idx],w_row[idx],row_mer[idx],res_cap,:$site,xs)" :
                       "Main.keep_production(s,k,$d,nk.R0[idx])"
        src = replace(src,key=>key[1:end-2]*" && !$hook))")
    end
    Base.include_string(Titan.NewtonKrylov,src,"trace_active")
end

function probe(lit,root,pin,out,step)
    verify_cloud_inputs(root,pin,step-1,step)
    _,cfg,bc=Experiment.restore(root;exact_runtime=true)
    s=archived_cloud_state(root,cfg,step-1)
    ref=archived_cloud_state(root,cfg,step)
    experiment[]=:all
    mkdir(out)
    advance_window(lit,root,out,s,cfg,bc,[_clock(ref)],i->false;through=step)
    for e in events
        Experiment.append_row(joinpath(out,"events.csv"),e)
    end
    verify_cloud_inputs(root,pin,step-1,step)
end

function trial(lit,root,pin,out,start,stop,arm)
    arm in (:he,:all) && 1<=start<stop || error("Expected he or all and increasing steps")
    verify_cloud_inputs(root,pin,start-1,stop)
    _,cfg,bc = Experiment.restore(root;exact_runtime=true)
    s = archived_cloud_state(root,cfg,start-1)
    goals = [_clock(archived_cloud_state(root,cfg,k)) for k in (start,stop)]
    mkdir(out)
    function begin_interval(i)
        experiment[] = i==1 ? :control : arm
        i==1
    end
    function record(st,nk)
        counts = ntuple(s->sum(n for ((j,k),n) in released if j==s;init=0),6)
        Experiment.append_row(joinpath(out,"ions.csv"),(;step=st.step,arm=experiment[],
            Heplus=st.x_chem[I_HEP,1],Hepp=st.x_chem[I_HEPP,1],
            Hp_calls=counts[1],H2_calls=counts[2],Hep_calls=counts[3],Hepp_calls=counts[4],
            Dp_calls=counts[5],HD_calls=counts[6]))
        empty!(released)
    end
    advance_window(lit,root,out,s,cfg,bc,goals,begin_interval;observe=record)
    verify_cloud_inputs(root,pin,start-1,stop)
end

# Cold restart with the actual solver from the project on the command
# line. The trial directory is read only and supplies comparison states
# after each successful advance. No instrumentation enters the solver.
function native(lit,root,pin,out,start,stop,reference)
    verify_cloud_inputs(root,pin,start,stop)
    _,cfg,bc = Experiment.restore(root;exact_runtime=true)
    s = archived_cloud_state(root,cfg,start)
    goal = _clock(archived_cloud_state(root,cfg,stop))
    mkdir(out)
    function compare(st,nk)
        expected,c = Titan.load_checkpoint(joinpath(reference,"trial-$(st.step).h5"))
        c==cfg && isequal(expected,st) || error("Trial mismatch at $(st.step)")
    end
    advance_window(lit,root,out,s,cfg,bc,[goal],i->false;observe=compare)
    verify_cloud_inputs(root,pin,start,stop)
end

if length(ARGS)==6 && ARGS[6]=="probe"
    install_release(trace=true)
    Base.invokelatest(probe,ARGS[1:4]...,parse(Int,ARGS[5]))
elseif length(ARGS)==8 && ARGS[7]=="native"
    native(ARGS[1:4]...,parse.(Int,ARGS[5:6])...,ARGS[8])
elseif length(ARGS)==7
    install_release()
    Base.invokelatest(trial,ARGS[1:4]...,parse.(Int,ARGS[5:6])...,Symbol(ARGS[7]))
else
    error("Expected TABLES RUN PIN OUT followed by STEP probe or START STOP {he|all|native TRIAL}")
end
