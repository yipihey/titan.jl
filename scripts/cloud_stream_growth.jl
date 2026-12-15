# Isolate the growth factors in 5c940226 and compare them with a
# one-step hold after error rejection. Restart each trajectory from
# the same original angular history and land on the same two-part clock.
using SHA
abspath(PROGRAM_FILE)==(@__FILE__) || error("Run in a fresh process")
length(ARGS)==8 || error("Expected TABLES RUN PIN SCHEDULE OUT STEP73 STEPS TARGET")
include("cloud_error_terms.jl")

const policy=Ref(:hold)
const decision=Ref{NamedTuple}()
const target=parse(Int,ARGS[8])
const goal=let rows=readlines(ARGS[7])[2:end]
    row=only(filter(r->startswith(r,"$target,"),rows))
    Tuple(parse.(Float64,split(row,',')[2:3]))
end

# Preserve the streaming driver's separate radiation retry limit. The
# ordinary PI controller and all physical caps still run after this.
function growth(original,it,cauchy,low_error,nnewton,nerror,radiation_retry)
    factor=if policy[]==:hold
        nerror>0 ? min(1.,original) : original
    elseif policy[]==:growth
        if nnewton>0
            0.90
        elseif radiation_retry
            original
        elseif cauchy
            it<=8 && low_error ? 1.05 : 0.90
        elseif it>=16
            clamp(15.0/it,0.85,0.95)
        elseif it>=12
            low_error ? 1.05 : 1.0
        elseif it>=9
            low_error ? 1.20 : 1.10
        elseif it>=7
            low_error ? 1.35 : 1.20
        else
            1.5
        end
    else
        error("Unknown policy")
    end
    decision[]=(;original,factor,it,cauchy,low_error,nnewton,nerror,radiation_retry)
    factor
end

function install_growth()
    file=joinpath(pkgdir(Titan),"src","solver","Trbdf2.jl")
    src=read(file,String)
    bytes2hex(sha256(src))=="7782985b424509e18fb6bdcc173a4928458abb74e37beb85528c386fb496537d" ||
        error("Review step controller")
    body=src[first(findfirst("function advance_step!(",src)):first(findfirst("export GAMMA",src))-1]
    marker="if st.ctrl.dt_prev > 0.0 && dt <= 1.001 * st.ctrl.dt_prev"
    count(marker,body)==1 || error("Missing growth limit")
    hook="fac_max=Main.growth(fac_max,max_st_it,has_cauchy,under_res,nrej_newton,nrej_err,radiation_retry)"
    Base.include_string(Titan.Trbdf2,replace(body,marker=>hook*"\n"*marker),file)
end

function identify!(contract,st)
    st.step==73 && _clock(st)<goal || error("Expected step 73 before target")
    for name in ("cloud_stream_growth.jl","ir_flight.jl","cloud_error_terms.jl","cloud_refinement.jl")
        contract["methods"][name]=Experiment.digest(joinpath(@__DIR__,name))
    end
    contract["trial"]=Dict("policy"=>String(policy[]),"steps"=>Experiment.digest(ARGS[7]),"target"=>target)
end

function observe!(dir,before,st,r,cap)
    _clock(before)<_clock(st)<=goal || error("Missed physical target")
    @assert !isempty(history) && all(x->x.step==st.step,history)
    @assert last(history).emax==r.err_est && last(history).dt==st.dt
    for row in history
        Experiment.append_row(joinpath(dir,"errors.csv"),row)
    end
    empty!(history)
    for (stage,line) in ((:midpoint,r.h2.midpoint),(:endpoint,r.h2.endpoint))
        Experiment.append_row(joinpath(dir,"lines.csv"),
            (;step=st.step,stage,line.solves,line.newton,line.gmres,line.relative,line.thermal))
    end
    Experiment.append_row(joinpath(dir,"growth.csv"),
        (;step=st.step,proposal=before.dt_next,cap,decision[]...))
end

driver=joinpath(@__DIR__,"cloud_ir_coupled.jl")
src=read(driver,String)
bytes2hex(sha256(src))=="d61fdbbc7f7b7c8731f935ab1b1f9ed2ce937812589f8fc92aada63504cfecde" ||
    error("Review transport and output hooks")
body=first(split(src,"if ARGS==[\"--test\"]"))
resume="st,s,history=read_stream(resume,cfg,initial,contract)"
record="record!(dir,st,stage,before,L,r,s,measured,nk.gmres_total-gm,cfg,bc)"
loop="for step in st.step+1:last_step"
sweep="projection=Val(:moment)"
count(sweep,body)==2 && all(x->count(x,body)==1,(loop,resume,record,"cap=Inf")) ||
    error("Unexpected driver")
length(readlines(ARGS[4]))<=74 || error("Prescribed steps overlap trial")
Base.include_string(Main,replace(body,
    "abspath(PROGRAM_FILE)==(@__FILE__) || error(\"Use a fresh Julia process\")"=>"",
    sweep=>"projection=IRFlight.Cache()",
    resume=>resume*"\n        identify!(contract,st)",
    loop=>"while _clock(st)<goal\n        step=st.step+1",
    "cap=Inf"=>"cap=refinement_cap(_clock(st),goal,st.dt_next,cfg.solver.dt_min,true)",
    record=>record*"\n        observe!(dir,before,st,r,cap)"),driver)

include("ir_flight.jl")
use_ray_rows!(ARGS[2])
install_error_trace()
install_growth()
mkdir(ARGS[5])
for trial in (:growth,:hold)
    policy[]=trial
    Base.invokelatest(run_cloud,ARGS[1:4]...,joinpath(ARGS[5],String(trial)),128,true,target,ARGS[6])
end
