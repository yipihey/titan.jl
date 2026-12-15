# Record the largest term in each family of the actual TR-BDF2 estimator
# on both accepted and discarded attempts. Run only in an offline process.
abspath(PROGRAM_FILE)==(@__FILE__) || error("Use a fresh Julia process")
include("cloud_saved_stages.jl")
include("cloud_gas_rows.jl")
using SHA: sha256

const peaks = Dict{Symbol,NamedTuple}()
const history = NamedTuple[]
const closures = NamedTuple[]

# Distinguish rejection at the angular check from failure to solve
# the coupled stage. The stepper counts both as Newton retries.
function track_closure(st,dt,theta,status,shared,sink,balance=nothing)
    reason = :material
    relative = thermal = minimum_I = shell = annulus = direction = ""
    if balance !== nothing
        relative,thermal = balance.relative,balance.thermal
        reason = :mean
        if sink[:ir_shift] !== nothing
            reason = status.converged ? :ok : :direction
            h = st.ir_history
            minimum_I = Inf
            i = 0
            for j in 1:st.nz, k in j:st.nz
                i += 1
                for d in 1:2
                    intensity = (sink[:ir_bath]+h[i,d])+h[i,d+2]
                    if intensity < minimum_I
                        minimum_I,shell,annulus,direction = intensity,k,j,d
                    end
                end
            end
            status.converged == (0<=minimum_I<Inf) || error("Angular decision mismatch")
        end
    end
    push!(closures,(;step=st.step+1,dt,theta,shared,reason,status.niters,status.ncauchy,
                     status.trueres,relative,thermal,minimum_I,shell,annulus,direction))
end

function install_closure_trace(root)
    file,body = stage_source(root)
    line = "status = _finish_ir!(status,st,old,sink,L,dt,θ)"
    fail = "result.converged || return status"
    count(line,body)==count(fail,body)==1 || error("Unknown angular check")
    hook = "Main.track_closure(st,dt,θ,status,allow_cross_stage_reuse,sink"
    Base.include_string(Titan.Trbdf2,replace(body,
        fail=>"result.converged || "*hook*")\n        "*fail,
        line=>line*"\n            "*hook*",balance)"),file)
end

function track(family,k,component,value,weight,scale,before,mid,after)
    if !haskey(peaks,family) || value>peaks[family].value
        peaks[family] = (;family,k,component,value,weight,scale,before,mid,after)
    end
    nothing
end

function finish_error(step,dt,rtol,emax,limit)
    maximum(r.value for r in values(peaks))==emax || error("Missed error term")
    for name in sort!(collect(keys(peaks)))
        push!(history,(;step,dt,rtol,emax,limit,peaks[name]...))
    end
    empty!(peaks)
end

function install_error_trace()
    src = read(joinpath(pkgdir(Titan),"src","solver","ErrorControl.jl"),String)
    bytes2hex(sha256(src))=="bedefb4152c51647b76c2739b2e91a11be1f28a67743d8b10f8d54f33be0742b" ||
        error("Unrecognized estimator")
    # k is a cell index except for velocity and convection, where it
    # is the array index of a face (origin at index one).
    for (family,var,idx,component,weight,scale) in (
        ("rho","rho","k","0","wc","0."),("T","T","k","0","wc","0."),
        ("E","E","k","g","wc*w_rad","efloor"),("x","x_chem","k","s","wc","xflr"),
        ("y","Y_nuc","k","i","1.","1.0e-2"),("u","u","j","0","wc_f","usc"),
        ("w","w","j","0","wc_f","wsc"))
        marker = family in ("rho","T") ? "emax = max(emax, e_rho, e_T)" : "emax = max(emax, e_$family)"
        sub = component=="0" ? idx : "$component,$idx"
        args = join(("$state.$var[$sub]" for state in ("st_n","st_g","st_1")),",")
        hook = "Main.track(:$family,$idx,$component,e_$family,$weight,$scale,$args)"
        count(marker,src)==1 || error("Changed error reduction")
        src = replace(src,marker=>hook*"\n"*marker)
    end
    code = replace(src,"return emax"=>
        "Main.finish_error(st_n.step+1,dt,rtol,emax,TRBDF2_ACCEPT_LIMIT)\nreturn emax")
    Base.include_string(Titan.Trbdf2,code,"cloud_error_trace")
end

function trace_errors(lit,root,pin,out,steps)
    save_stages(lit,root,pin,out,steps)
    for row in history
        Experiment.append_row(joinpath(out,"errors.csv"),row)
    end
    for row in closures
        Experiment.append_row(joinpath(out,"angular.csv"),row)
    end
end

if !isempty(ARGS) && first(ARGS)=="--angular"
    popfirst!(ARGS)
    install_closure_trace(ARGS[2])
end
install_error_trace()
Base.invokelatest(trace_errors,ARGS[1:4]...,parse.(Int,ARGS[5:end]))
