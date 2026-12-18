# Process-local diagnostic. Projected histories in the checkpoint are
# untouched. Remove the current stationary projection only in the input
# to the transient sweep. Restore its exact contribution in the energy row.
import Titan.TimeRays as IR
using Titan.Residuals: _face_tie, _ir_face_power, _match_ir!, value

function reference_input(w,geo,history,bath,χ::Vector{S},q,edge,cfg) where S
    cfg.radiation.matched_ir && cfg.radiation.reconstruct_ir || error("Need projected rays")
    g=geo.disk
    n=length(χ)
    # The time depth across the whole diameter is at most one relative
    # spacing. Use the same angular reconstruction as the transient step.
    h=2geo.r[end]/eps(Float64)
    orig=IR.field(g,history)
    steady=IR.field(g,similar(history,S))
    exits=similar(steady.outward)
    IR.advance!(steady,orig,g,χ,q,h,0.;exits,profile_bath=bath)
    f=view(w.f_edd,1,:)
    IR.factors!(f,geo,steady,bath)
    m=_match_ir!(w,geo,steady,exits,bath,h,χ,edge,cfg)
    m.valid || error("Invalid stationary gain")
    # The frozen preconditioner projects all angular inputs to Float64.
    project(x)=S===Float64 ? value(x) : x
    delta=zeros(S,n+1)
    for j in 2:n
        wt=_face_tie(w,1,j,cfg.radiation)
        value(wt)==1 && continue
        delta[j]=steady.power_c[j]-project(_ir_face_power(w,j,f[j],wt,edge))
    end
    removed=similar(χ)
    for k in eachindex(χ)
        rate=(delta[k+1]-(delta[k]+m.increments[k]))/g.volume[k]
        if iszero(value(χ[k]))
            iszero(value(rate)) || error("Singular stationary correction")
            removed[k]=zero(S)
        else
            removed[k]=rate/χ[k]
        end
    end
    all(k->value(bath+steady.energy[k]+removed[k])>0,1:n) || error("Invalid projected energy")
    subtract_offset(g,history,bath,orig,steady,removed)
end

function subtract_offset(g,history,bath,orig,steady,removed::Vector{S}) where S
    n=length(removed)
    adjusted=IR.field(g,similar(history,S))
    for i in eachindex(g.turn), k in g.turn[i]:n
        idx=g.offset[i]+k
        J=bath+steady.energy[k]
        value(J)>0 || error("Invalid reference intensity")
        for (a,b,c,d,r,t) in (
            (adjusted.inward,adjusted.in_lo,orig.inward,orig.in_lo,steady.inward,steady.in_lo),
            (adjusted.outward,adjusted.out_lo,orig.outward,orig.out_lo,steady.outward,steady.out_lo))
            offset=removed[k]*(((bath+r[idx])+t[idx])/J)
            a[idx],b[idx]=IR._store(c[idx],d[idx]-offset)
        end
    end
    adjusted,removed
end

# For a segment mean M (departure from the bath), the stationary exit
# is exp(-x)/w * (M-v Q) + w Q. Removing fraction b of total stored
# intensity subtracts exp(-x)/w * (M+bath) b from this exit.
function exit_terms(g,i,k,high,lo,bath,χ,q)
    index=g.offset[i]+k
    L=g.length[index]
    x,Q=χ[k]*L,q[k]*L
    w,v,_=IR.ray_weights(x)
    t=exp(-x)/w
    t*((high[index]-v*Q)+lo[index])+w*Q,t*((bath+high[index])+lo[index])
end

# Infer the steady component from stored means in adjacent shells.
# At face j the ray-minus-moment power/c is d - a b[j-1] + c b[j].
# Only the fraction wt of the incoming difference remains after the gain.
function adjacent_input(w,geo,history,bath,χ::Vector{S},q,edge,cfg) where S
    g=geo.disk
    n=length(χ)
    orig=IR.field(g,history)
    energy=IR.moments!(orig,g) .+ bath
    f=view(w.f_edd,1,:)
    IR.factors!(f,geo,orig,bath)
    project(x)=S===Float64 ? value(x) : x
    lower=zeros(S,n)
    diag=χ .* g.volume .* energy
    upper=zeros(S,n)
    rhs=zeros(S,n)
    for j in 2:n
        wt=project(_face_tie(w,1,j,cfg.radiation))
        value(wt)==1 && continue
        d=a=c=zero(S)
        for i in 1:(j-1)*g.rings
            out,left=exit_terms(g,i,j-1,orig.outward,orig.out_lo,bath,χ,q)
            incident,right=exit_terms(g,i,j,orig.inward,orig.in_lo,bath,χ,q)
            d+=g.area[i]*(out-incident)
            a+=g.area[i]*left
            c+=g.area[i]*right
        end
        d-=project(_ir_face_power(w,j,f[j],wt,edge))
        diag[j-1]+=a
        upper[j-1]=-c
        rhs[j-1]+=d
        diag[j]+=wt*c
        lower[j]=-wt*a
        rhs[j]-=wt*d
    end
    for k in 1:n
        if iszero(value(diag[k]))
            iszero(value(rhs[k])) && iszero(value(lower[k])) && iszero(value(upper[k])) ||
                error("Undetermined correction")
            diag[k]=one(S)  # No equation and no correction in vacuum.
        end
        if k>1
            factor=lower[k]/diag[k-1]
            diag[k]-=factor*upper[k-1]
            rhs[k]-=factor*rhs[k-1]
        end
        value(diag[k])>0 || error("Nonpositive projection pivot")
    end
    b=similar(rhs)
    for k in n:-1:1
        b[k]=(k==n ? rhs[k] : rhs[k]-upper[k]*b[k+1])/diag[k]
        value(b[k])<1 || error("Nonpositive unprojected intensity")
    end
    subtract_offset(g,history,bath,orig,orig,b .* energy)
end

# A single simulation per process, one worker. Only the frozen numerical
# reference is cached. Recompute it before each advance, including restart.
const past_projection=Ref{Tuple{Vector{Float64},Vector{Float64}}}()
function freeze_projection(w,geo,history,bath,χ,q,edge,cfg)
    _,removed=adjacent_input(w,geo,history,bath,χ,q,edge,cfg)
    stored=IR.moments!(IR.field(geo.disk,history),geo.disk) .+ bath
    past_projection[]=(copy(χ),removed ./ stored)
end

function prior_input(w,geo,history,bath,χ::Vector{S},q,edge,cfg) where S
    old_chi,ratio=past_projection[]
    orig=IR.field(geo.disk,history)
    energy=IR.moments!(orig,geo.disk) .+ bath
    removed=similar(χ)
    for k in eachindex(χ)
        # Test the fraction of the prior extinction still present in
        # this shell. Increasing opacity cannot create a past correction.
        overlap=old_chi[k]==0 ? zero(S) : min(one(S),χ[k]/old_chi[k])
        removed[k]=overlap*ratio[k]*energy[k]
    end
    subtract_offset(geo.disk,history,bath,orig,orig,removed)
end

function projection_workspace(st,cfg,bc,L,dt)
    R=Titan.Residuals
    old=R.build_old_stage(st,cfg;ir_snapshot=true)
    Titan.Trbdf2._line_snapshot(st,old,cfg,bc,L,dt,1.,nothing)
    w=R._resid_ws(Float64,st.nz,L.ng,L.ns,st.nnuc)
    @assert w.Tθ==st.T && w.dθ==st.rho
    old,w
end

function prepare_projection(st,cfg,bc,L,dt)
    R=Titan.Residuals
    old,w=projection_workspace(st,cfg,bc,L,dt)
    T=bc.T_rad_outer
    @assert T==cfg.radiation.t_cmb
    ng=L.ng
    edges=cfg.radiation.edges_ev
    scale=Titan.Constants.A_RAD*T^4
    bath=scale*Titan.MultigroupRad.planck_group_fracs!(zeros(ng),T,ng,edges)[1]
    dip=Titan.MultigroupRad.planck_dB_group_fracs!(zeros(ng),T,ng,edges)
    edge=(4/3)*scale*dip[1]-(4/3)*bath
    χ,q=similar(st.rho),similar(st.rho)
    R._ir_coefficients!(χ,q,w,bc,bath,true)
    freeze_projection(w,old.ir.grid,st.ir_history,bath,χ,q,edge,cfg)
end

function install_reference(method=:reference_input;infer_prior=true)
    @assert method in (:reference_input,:adjacent_input,:prior_input,:face_input)
    dir=joinpath(pkgdir(Titan),"src")
    source=joinpath(dir,"hydro/ResidualAssembly.jl")
    supported=("7e488dfb5af5743429208859c5c1d89c7e7f5e25f86445a7d41f5ae661f24c3e",)
    @assert Experiment.digest(joinpath(dir,"hydro/IRPower.jl"))==
        "c5bfe8f81c49501a72289f6bc7f5cd9bebeabe12336abd1e0024e3f437d475a1"
    p,split=pinned_method(joinpath(dir,"radiation/TimeRays.jl"),"split_streaming!";
        supported=("5e915092143493fb14c3df0b28bd17700442588824ce34daae38211203f02b97",))
    split=replace(split,"split_streaming!"=>"split_reference!",
        "increments=nothing)"=>"increments,removed)",
        "J = bath + field.energy[k]"=>"""
        shift[k] += removed[k]/(1+h*chi[k])
        field.change[k] -= removed[k]
        J = bath + field.energy[k]""")
    Base.include_string(IR,split,p)
    _,advance=pinned_method(source,"_ir_advance!";supported)
    _,finish=pinned_method(source,"_ir_history!";supported)
    advance=replace(advance,"TimeRays.advance!(out,old,"=>"""
        input,removed=Main.$method(w,stage.grid,stage.old,bath,χ,emit,edge,cfg)
        sink===nothing || (sink[:ir_removed]=removed)
        TimeRays.advance!(out,input,""")
    finish=replace(finish,"split_streaming!"=>"split_reference!",
        "match === nothing ? nothing : match.increments)"=>"match.increments,sink[:ir_removed])")
    Base.include_string(Titan.Residuals,advance*finish,source)
    if (method==:prior_input && infer_prior) || method==:face_input
        file,step=pinned_method(joinpath(dir,"solver/Trbdf2.jl"),"advance_step!";
            supported=("24081e39348456f38d323e9560b4504c320dd426f37ba3d87209d831a263b187",))
        marker="    st_n = copy(st)"
        @assert count(marker,step)==1
        setup=method==:face_input ? :prepare_faces : :prepare_projection
        step=replace(step,marker=>"    Main.$setup(st,cfg,bc,L,st.dt_next)\n"*marker)
        Base.include_string(Titan.Trbdf2,step,file)
    end
end
