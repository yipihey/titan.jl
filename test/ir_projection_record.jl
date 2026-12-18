# Offline observation only. A converged stage can still be rejected.
# Publish its correction only after the integrator commits this history.
using HDF5: h5open
using SHA: sha256

struct ProjectionRecord
    chi::Vector{Float64}
    shift::Vector{Float64}
    mean::Vector{Float64}
    history::Vector{UInt8}
end
const pending_projection=Ref{Union{ProjectionRecord,Nothing}}(nothing)
ray_hash(history)=sha256(reinterpret(UInt8,vec(history)))

function record_projection(h,sink)
    mean=sink[:ir_bath] .+ sink[:ir_sweep].energy
    pending_projection[]=ProjectionRecord(copy(sink[:ir_chi]),copy(sink[:ir_shift]),
                                          mean,ray_hash(h))
end

function install_recorder()
    path=joinpath(pkgdir(Titan),"src/solver/H2Coupling.jl")
    file,body=pinned_method(path,"_accept_ir!";
        supported=("e1fee1f7f52f0a9cf920f9f96a8f70d14a880790b666033e72b5028600eee721",))
    marker="    true\nend"
    @assert count(marker,body)==1
    body=replace(body,marker=>"    θ==1 && Main.record_projection(h,sink)\n"*marker)
    Base.include_string(Titan.Trbdf2,body,file)
end

function verify_record(p,s)
    @assert p.history==ray_hash(s.ir_history)
    @assert size(p.mean)==size(p.shift)==size(p.chi)==(s.nz,)
    @assert all(x->0<=x<Inf,p.chi) && all(isfinite,p.shift)
    @assert all(x->0<x<Inf,p.mean) && all(p.shift .< p.mean)
    p
end

function write_projection(out,s,checkpoint)
    p=verify_record(something(pending_projection[]),s)
    file=joinpath(out,"projection-$(s.step).h5")
    @assert !ispath(file)
    h5open(file,"w") do f
        f["version"]=1
        f["checkpoint_sha256"]=Experiment.digest(checkpoint)
        f["step"]=s.step
        f["clock"]=collect(_clock(s))
        f["history_sha256"]=p.history
        f["chi_cm_inv"]=p.chi
        f["shift"]=p.shift
        f["mean"]=p.mean
    end
    pending_projection[]=nothing
    p
end

function read_projection(file,s,checkpoint)
    p=h5open(file,"r") do f
        @assert read(f["version"])==1 && read(f["step"])==s.step
        @assert read(f["clock"])==collect(_clock(s))
        @assert read(f["checkpoint_sha256"])==Experiment.digest(checkpoint)
        ProjectionRecord(read(f["chi_cm_inv"]),read(f["shift"]),read(f["mean"]),read(f["history_sha256"]))
    end
    verify_record(p,s)
end

# The same previous endpoint is used for both stages and every retry.
# advance_window invokes observe only after saving the accepted step.
function track_projection(s,file,checkpoint,dir)
    function activate(p)
        past_projection[]=(p.chi,p.shift ./ p.mean)
    end
    pending_projection[]=nothing
    activate(read_projection(file,s,checkpoint))
    function committed(state,nk)
        path=joinpath(dir,"trial-$(state.step).h5")
        activate(write_projection(dir,state,path))
    end
end

# The moment row enters with 1-w on each face. On the inner face,
# the outgoing gain has already propagated 1-w of the discrepancy.
# Fit one retention factor a by minimizing the two squared distances
# |old - a new|² + |new - a old|² in this pair of coefficients.
const previous_faces=Ref{Vector{Float64}}()
function face_weights(w,cfg,S)
    wt=ones(S,length(w.dθ)+1)
    for j in 2:length(w.dθ)
        x=_face_tie(w,1,j,cfg.radiation)
        wt[j]=S===Float64 ? value(x) : x
    end
    wt
end

function prepare_faces(st,cfg,bc,L,dt)
    _,w=projection_workspace(st,cfg,bc,L,dt)
    previous_faces[]=face_weights(w,cfg,Float64)
end

function retention(old,new,k)
    u,v=old[k]*(1-old[k]),1-old[k+1]
    x,y=new[k]*(1-new[k]),1-new[k+1]
    denom=(u*u+v*v)+(x*x+y*y)
    iszero(value(denom)) ? zero(denom) : 2*(u*x+v*y)/denom
end

function face_input(w,geo,history,bath,χ::Vector{S},q,edge,cfg) where S
    _,ratio=past_projection[]
    old=previous_faces[]
    wt=face_weights(w,cfg,S)
    orig=IR.field(geo.disk,history)
    energy=IR.moments!(orig,geo.disk) .+ bath
    removed=[retention(old,wt,k)*ratio[k]*energy[k] for k in eachindex(χ)]
    subtract_offset(geo.disk,history,bath,orig,orig,removed)
end
