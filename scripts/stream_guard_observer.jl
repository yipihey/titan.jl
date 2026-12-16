# Diagnostic replay only. Load with -L before cloud_stream_observe.jl.
# Report the two shells at the first failed IR face, then raise the
# original error. A trial evaluation need not be an accepted state.
using SHA: sha256
let
    @assert basename(PROGRAM_FILE)=="cloud_stream_observe.jl"
    path=joinpath(@__DIR__,"cloud_ir_coupled.jl")
    src=read(path,String)
    @assert bytes2hex(sha256(src))=="d61fdbbc7f7b7c8731f935ab1b1f9ed2ce937812589f8fc92aada63504cfecde"
    signature="function use_ray_rows!(root)"
    guard="error(\"Ray substitution requires pure streaming\")"
    @assert count(signature,src)==count(guard,src)==1
    body=first(split(last(split(src,signature)),"if ARGS==[\"--test\"]"))
    report="""
        Main.report_ir_face(j,dt,θ,value(tau_pair),value(wt),cfg.radiation.flux_tie_lo,
                            rθ,dθ,Tθ,chi_m)
    """
    # The observer passes ARGS[2] as a String, so this method takes
    # precedence over the original untyped one in this process only.
    Base.include_string(Main,"function use_ray_rows!(root::String)"*
        replace(body,guard=>report*guard),path)
end

function report_ir_face(j,dt,theta,tau,weight,limit,r,rho,temp,chi)
    for k in j-1:j
        width=value(r[k+1]-r[k])
        opacity=value(chi[1,k])
        density=value(rho[k])
        Experiment.append_row(joinpath(ARGS[6],"ir-guard.csv"),
            (;face=j,dt,theta,tau,weight,limit,k,width,density,T=value(temp[k]),
              opacity,depth=density*opacity*width))
    end
end
