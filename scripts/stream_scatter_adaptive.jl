# Isolated mixed-row proposal. Same material and angular equations as
# stream_scatter_probe.jl, with a measured convergence criterion instead
# of a prescribed number of elastic scattering sweeps.
using TOML, SHA
@assert basename(PROGRAM_FILE)=="stream_mixed_probe.jl"
include("ir_scatter_acceleration.jl")
const scatter_solver=TOML.parsefile(joinpath(ARGS[2],"config.toml"))["solver"]
const scatter_tol=scatter_solver["newton_tol"]
const scatter_limit=scatter_solver["newton_max_iter"]
const scatter_counts=zeros(Int,scatter_limit)
const scatter_inner=Ref(0)

# Use the original prepared inputs and AD scratch, exposing the first
# pass mean also for residuals that do not request a saved history.
let file=joinpath(@__DIR__,"cloud_ir_coupled.jl")
    src=read(file,String)
    @assert bytes2hex(sha256(src))=="d61fdbbc7f7b7c8731f935ab1b1f9ed2ce937812589f8fc92aada63504cfecde"
    body=src[first(findfirst("function transport!(",src)):first(findfirst("# Override only",src))-1]
    Base.include_string(Main,replace(body,"function transport!("=>"function seed_scattering!(",
                                     "    out,pressure\n"=>"    out,pressure,first\n"),file)
end

function transport!(s,Eguess,bath,dt::Float64,theta,chi,q,scatter,sink)
    source=copy(q)
    out,p,seed=seed_scattering!(s,Eguess,bath,dt,theta,chi,q,scatter,sink)
    old=theta==0.5 ? s.old : s.midpoint
    input=isnothing(sink) ? s.prepared.input : old
    h=C_LIGHT*(theta==0.5 ? dt*(1+B_BDF) : dt)
    for pass in 2:scatter_limit
        defect=scatter_defect(out.average.-seed,scatter,h,bath,out.energy)
        if defect<=scatter_tol
            scatter_counts[pass]+=1
            if !isnothing(sink)
                sink[:characteristics]=merge(sink[:characteristics],(;first=seed,pass,defect))
            end
            return out,p
        end
        pass==scatter_limit && break
        seed,n=scatter_prediction(s.geometry.disk,chi,h,bath,scatter,seed,out,scatter_tol,scatter_limit)
        scatter_inner[]+=n
        for k in eachindex(q)
            q[k]=source[k]+scatter[k]*(seed[k]-(Eguess[k]-bath))
        end
        CT.advance!(out,input,s.geometry.disk,chi,q,h,bath;pressure=p,projection=Val(:moment))
    end
    error("Scattering did not converge within the trial work budget")
end

function record!(dir::String,st,stage,before,L,r,s,measured,nlinear::Int,cfg,bc)
    invoke(record!,Tuple{String,Vararg{Any,10}},dir,st,stage,before,L,r,s,measured,nlinear,cfg,bc)
    @assert scatter_tol==cfg.solver.newton_tol && scatter_limit==cfg.solver.newton_max_iter
    @assert sum(scatter_counts)==s.calls
    for (i,a) in enumerate(s.stages),k in 1:st.nz
        Experiment.append_row(joinpath(dirname(dir),"scatter.csv"),
            (;step=st.step,i,k,a.pass,a.defect,scatter=a.scatter[k],seed=a.first[k]))
    end
    Experiment.append_row(joinpath(dirname(dir),"adaptive.csv"),
        (;step=st.step,tol=scatter_tol,limit=scatter_limit,s.calls,
          sweeps=sum(i*n for (i,n) in enumerate(scatter_counts)),inner=scatter_inner[],
          peak=findlast(>(0),scatter_counts),driver=Experiment.digest(@__FILE__),
          method=Experiment.digest(joinpath(@__DIR__,"ir_scatter_acceleration.jl"))))
    fill!(scatter_counts,0)
    scatter_inner[]=0
end
