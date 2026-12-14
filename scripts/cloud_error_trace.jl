# Record the largest term in each family of the actual TR-BDF2 estimator
# on both accepted and discarded attempts. Run only in an offline process.
abspath(PROGRAM_FILE)==(@__FILE__) || error("Use a fresh Julia process")
include("cloud_saved_stages.jl")
using SHA: sha256

const peaks = Dict{Symbol,NamedTuple}()
const history = NamedTuple[]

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
end

install_error_trace()
Base.invokelatest(trace_errors,ARGS[1:4]...,parse.(Int,ARGS[5:end]))
