"""Spherical six-group continuum and finite primordial chemistry.
One backward Euler solve. The two radiation moments use Titan's stationary
angular closure, with time storage in the energy and thick flux equations.
"""
module IonTransport

import ..IonExchange as X
import ..PrimordialCell as Cell
import ..PrimordialTR as TR
import ..ReactingFlow as Flow
using ..MolecularInventory: InvalidProposal
using Titan.Constants: A_RAD, C_LIGHT
using Titan.Residuals: _thin_flux_over_c, _outer_flux_over_c, _angular_coefficients, _ir_update
using Titan.Residuals: _radiation_face_energy, _work_pressure, _thin_work_pressure
using Titan.MultigroupRad: vefq, interface_chi, flux_tie_weight, planck_group_fracs!
using Titan.BezierVEF: bezier_eddfac!
using Titan.MeshMotion: zone_volume
using LinearAlgebra
using StaticArrays
using ForwardDiff

const NG=6
const N=11+NG
struct InvalidTransport <: InvalidProposal
    index::CartesianIndex{2}
end

function geometry(r,cells,ot,rad)
    @assert rad.enabled && rad.ngroups==NG && !rad.compton && rad.outer_bc==:cmb
    @assert all(c->c.pt.g_lw==3 && c.pt.edges_ev==rad.edges_ev,cells)
    @assert r[1]==0 && all(diff(r).>0) && length(r)==length(cells)+1
    volume=[zone_volume(r[k],r[k+1],true) for k in eachindex(cells)]
    rho=getproperty.(cells,:rho)
    mass=volume.*rho
    bath=zeros(NG)
    planck_group_fracs!(bath,rad.t_cmb,NG,rad.edges_ev)
    bath .*= A_RAD*rad.t_cmb^4
    (;r,cells,ot,rad,volume,rho,mass,bath,area=4π.*r.^2,width=diff(r))
end

function forcing(model,old,dt)
    [begin
        x=model.cells[k]
        s=old.gas[k]
        moving=hasproperty(model,:motion)
        history=moving ? s.z*(x.rho/s.rho) : s.z
        trial=merge(x,(T=s.T,E=old.E[:,k],d=TR.material(x.d,history)))
        energy=moving ? s.energy+model.motion[k].heat/model.mass[k] : s.energy
        dv=moving ? model.motion[k].dv : 0.
        target=Cell.PressureWork(energy,s.totals[4]*x.rho,s.pressure,dv,true)
        (;trial,target,history,dt,width=model.width[k],model.ot)
    end for k in eachindex(model.cells)]
end

function local_state(a,c,y)
    x=merge(a.trial,(interval=(a.dt,c[4],a.width),))
    X.residual(x,c[1:3],a.history,a.target,a.ot,y,Val(NG))
end

function closure(m,states)
    n=length(states)
    f=zeros(NG,n)
    h=zeros(NG,n+1)
    outer=zeros(NG)
    depth=zeros(n)
    source=zeros(n)
    for g in 1:NG
        for k in 1:n
            s=states[k]
            a=s.rates
            mol=g==m.cells[k].pt.g_ir ? a.mol : nothing
            depth[k],source[k]=_angular_coefficients(m.rho[k],s.T,s.E[g],a.χ[g],
                a.planck[g],a.emission[g],a.scattering[g],mol)
        end
        v=bezier_eddfac!(view(f,g,:),view(h,g,:),m.r,depth,source;
                          I_out=m.bath[g]*C_LIGHT/(4π),inner_reflect=true,spherical=true)
        outer[g]=v.g_out
    end
    (;f,h,outer)
end

# Eliminate F/c exactly from Titan's first moment, including its
# optical-depth blend with the upwind angular flux. One shared face power
# enters the left and right gas+radiation equations with opposite signs.
function moment_coefficients(m,fac,old,dt,g,j,x)
    el,er,cl,cr=x
    r=m.r
    area=m.area[j]
    ml,mr=m.mass[j-1],m.mass[j]
    dl,dr=m.rho[j-1],m.rho[j]
    chi=interface_chi(cl,cr,ml,mr,area,m.rad.slab_flux)
    tau=(dl*cl*m.width[j-1]+dr*cr*m.width[j])/2
    w=flux_tie_weight(tau,m.rad.flux_tie_lo,m.rad.flux_tie_hi)
    fl,fr=fac.f[g,j-1],fac.f[g,j]
    q=vefq(fl,fr,r[j-1],r[j],r[j+1],true)
    inertia=(ml+mr)/((dl+dr)*C_LIGHT*dt)
    drag=(ml+mr)*chi/2
    moving=hasproperty(m,:motion)
    initial=moving ? (ml+mr)/((old.gas[j-1].rho+old.gas[j].rho)*C_LIGHT*dt) : inertia
    (;chi,w,inertia,initial,drag,left=fl*el/q,right=q*fr*er)
end

function flux(m,fac,old,dt,g,j,x)
    (;w,inertia,initial,drag,left,right)=moment_coefficients(m,fac,old,dt,g,j,x)
    area=m.area[j]
    el,er=x
    moving=hasproperty(m,:motion)
    source=initial*(old.F[g,j]/C_LIGHT)+area*(left-right)
    drift=moving ? m.v[j]*m.dipole[g]/C_LIGHT : 0.
    numerator=(1-w)*source+w*area*(_thin_flux_over_c(fac.h[g,j],el,er)-drift)
    denominator=(1-w)*(inertia+drag)+w*area
    C_LIGHT*numerator/denominator
end

edge(states,g,j)=SVector(states[j-1].E[g],states[j].E[g],
                          states[j-1].rates.χ[g],states[j].rates.χ[g])

# For an untied face the solved first moment gives
#   (drag + inertia) F/c = A (P_left - P_right) + initial F_old/c.
# The drag fraction of the shared pressure combines with the pressure
# difference to give each shell its own pressure. Retain the complementary
# fraction of shared work explicitly. This avoids subtracting both large
# opposite pressure terms at a dark front and almost equal flux histories
# on short steps. Compute both weights directly to retain the smaller one.
@inline function shell_work(c,ml,mr,A,v,F,Fold,offset,work)
    if iszero(c.w)
        total=c.inertia+c.drag
        shared=(c.inertia/total)*work
        local_speed=(c.drag/total)*v
        previous=c.initial*(Fold/C_LIGHT)/(ml+mr)
        return shared+local_speed*(A*(c.left+offset)+ml*previous),
              -shared+local_speed*(-A*(c.right+offset)+mr*previous)
    end
    # Tied flux contains a separate angular constraint.
    force=v*c.chi*F/(2C_LIGHT)
    work+ml*force, -work+mr*force
end

# Conservative Lagrangian work in the same convention as ResidualAssembly.
# The power from a face enters its two neighbours with opposite signs.
# The force term transfers the corresponding work to the face kinetic energy.
function moving_work!(div,m,old,states,fac,F,dt)
    n=length(states)
    E=hcat(getproperty.(states,:E)...)
    rc=(m.r[1:end-1].+m.r[2:end])./2
    χ=zeros(size(F))
    work=zeros(size(F))
    net=zeros(n)
    for g in 1:NG
        fill!(net,0.)
        offset=m.dipole[g]-(4/3)*m.bath[g]
        work[g,end]=m.area[end]*m.v[end]*(fac.f[g,end]*E[g,end]+offset)
        net[end]=work[g,end]
        for j in 2:n
            c=moment_coefficients(m,fac,old,dt,g,j,edge(states,g,j))
            ml,mr=m.mass[j-1],m.mass[j]
            χ[g,j]=c.chi
            fl,fr=fac.f[g,j-1],fac.f[g,j]
            ew=_radiation_face_energy(view(E,g,:),m.r,rc,m.v[j],j,n)
            thin=_thin_work_pressure(fl,fr,rc[j-1],m.r[j],rc[j],ew)
            p=_work_pressure(c.left,c.right,ml,mr,thin,c.w)
            work[g,j]=m.area[j]*m.v[j]*(p+offset)
            l,r=shell_work(c,ml,mr,m.area[j],m.v[j],F[g,j],old.F[g,j],offset,work[g,j])
            net[j-1]+=l
            net[j]+=r
        end
        for k in 1:n
            # The imposed surface velocity has no evolved half-cell momentum.
            # E_new-E_old is already in local_state. Use swept volume to
            # keep slow envelope motion below the spacing of face radii.
            div[g,k]+=(old.E[g,k]*m.mass[k]*m.motion[k].dv+dt*net[k])/m.volume[k]
        end
    end
    (;work,χ,accel=vec(sum(χ.*F,dims=1))./C_LIGHT)
end

function evaluate(m,old,dt,a,y;fixed=nothing,columns=nothing,ir_lo=old.ir_lo)
    n=length(a)
    c=isnothing(columns) ? Flow.columns([(;z=v) for v in y],m.width) : columns
    states=[local_state(a[k],c[k],y[k]) for k in 1:n]
    fac=isnothing(fixed) ? closure(m,states) : fixed
    F=zeros(NG,n+1)
    for g in 1:NG
        for j in 2:n
            F[g,j]=flux(m,fac,old,dt,g,j,edge(states,g,j))
        end
        # The exterior flux is affine in E at fixed angular closure.
        # Near the CMB a sub-ulp change in IR can dominate the energy
        # residual of the dilute surface gas. Keep the same low word
        # as storage and apply the existing boundary tangent to it.
        escaped=_outer_flux_over_c(fac.outer[g],states[end].E[g],m.bath[g])
        g==1 && (escaped+=fac.outer[g]*ir_lo[end])
        F[g,end]=C_LIGHT*escaped
        hasproperty(m,:motion) && (F[g,end]-=m.v[end]*m.dipole[g])
    end
    power=F.*transpose(m.area)
    div=diff(power,dims=2).*transpose(dt./m.volume)
    motion=hasproperty(m,:motion) ? moving_work!(div,m,old,states,fac,F,dt) : nothing
    raw=zeros(N,n)
    scale=similar(raw)
    thermal=[r.d.nH_tot*Cell.K_BOLTZ*old.gas[k].T for (k,r) in enumerate(states)]
    for k in 1:n
        s=states[k]
        raw[:,k]=s.raw
        scale[:,k]=s.scales
        # The change in a cloud shell can be smaller than one ulp of
        # the nearly uniform CMB. Carry Titan's IR remainder in storage
        # on both sides of the matter+radiation exchange.
        tail=ir_lo[k]-old.ir_lo[k]
        raw[12,k]+=tail
        raw[11,k]+=(sum(view(div,:,k))+tail)/thermal[k]
        # H₂ lines are a separate spectrum. Their signed face power
        # leaves matter exactly once and never enters a group source.
        if hasproperty(m,:linepower)
            raw[11,k]+=dt*m.linepower[k]/m.volume[k]/thermal[k]
        end
        for g in 1:NG
            raw[11+g,k]+=div[g,k]
            scale[11+g,k]+=dt/m.volume[k]*(abs(power[g,k])+abs(power[g,k+1]))
        end
    end
    score,where=findmax(abs.(raw./scale))
    isfinite(score) || throw(InvalidTransport(where))
    merit=max(score,maximum(k->abs(TR.helium_direction(states[k],a[k].history[10],dt).raw[10]),1:n))
    (;states,fac,y,F,power,div,raw,scale,thermal,score,where,c,merit,ir_lo,motion)
end

function derivative(a,c,y,helium)
    function f(v)
        s=local_state(a,c,v)
        d=helium ? TR.helium_direction(s,a.history[10],a.dt) : s
        vcat(collect(d.raw),s.rates.χ,s.pressure)
    end
    ForwardDiff.jacobian(f,collect(y)).*transpose(y)
end

# Differentiate every local rate and both neighbouring opacities.
# Hold angular factors and exterior columns fixed in the matrix only.
function blocks(m,old,dt,a,t,helium)
    n=length(a)
    J=[derivative(a[k],t.c[k],t.y[k],helium) for k in 1:n]
    raw=copy(t.raw)
    scale=copy(t.scale)
    if helium
        for k in 1:n
            raw[10,k]=TR.helium_direction(t.states[k],a[k].history[10],dt).raw[10]
            scale[10,k]=1.
        end
    end
    D=[A[1:N,:] for A in J]
    L=[zeros(N,N) for _ in 2:n]
    U=[zeros(N,N) for _ in 2:n]
    function add!(block,k,g,v,sign)
        w=sign*dt*m.area[sign>0 ? k+1 : k]/m.volume[k]
        @views block[11+g,:].+=w.*v
        @views block[11,:].+=(w/t.thermal[k]).*v
    end
    for g in 1:NG
        for j in 2:n
            x=edge(t.states,g,j)
            grad=ForwardDiff.gradient(v->flux(m,t.fac,old,dt,g,j,v),x)
            left=grad[3].*J[j-1][N+g,:]
            right=grad[4].*J[j][N+g,:]
            left[11+g]+=grad[1]*x[1]
            right[11+g]+=grad[2]*x[2]
            add!(D[j-1],j-1,g,left,1)
            add!(U[j-1],j-1,g,right,1)
            add!(L[j-1],j,g,left,-1)
            add!(D[j],j,g,right,-1)
        end
        v=zeros(N)
        v[11+g]=C_LIGHT*t.fac.outer[g]*t.states[n].E[g]
        add!(D[n],n,g,v,1)
    end
    (;D,L,U,raw,scale,J)
end

function correction(B)
    (;D,L,U)=B
    n=length(D)
    b=copy(B.raw)
    for k in 1:n
        s=view(B.scale,:,k)
        D[k]./=s
        @views b[:,k]./=s
        k<n && (U[k]./=s)
        if k>1
            L[k-1]./=s
            D[k].-=L[k-1]*U[k-1]
            @views b[:,k].-=L[k-1]*b[:,k-1]
        end
        factor=lu!(D[k])
        k<n && ldiv!(factor,U[k])
        ldiv!(factor,view(b,:,k))
    end
    for k in n-1:-1:1
        @views b[:,k].-=U[k]*b[:,k+1]
    end
    all(isfinite,b) || error("Invalid coupled correction")
    b
end

# Positive increments are additive to avoid overshooting the Newton
# target exponentially. Negative increments stay positive in log space.
# The logarithmic helium balance uses a log update in both directions.
function update(y,correction,factor,accelerated,ir_lo,k)
    ir,ir_lo[k]=_ir_update(y[12],ir_lo[k],-factor*correction[12])
    SVector{N}(ntuple(N) do i
        i==12 && return ir
        z=-factor*correction[i]
        ratio=accelerated && i!=10 && z>=0 ? 1+z : exp(z)
        y[i]*ratio
    end)
end

# Estimate the unshielded dissociation exposure of a relative field
# perturbation and of the integrated defect held over the entire step.
# Neither is a bound on the error after propagation to another shell.
function weak_lw(a,s,residual,thermal,tol,allowance)
    x=a.trial
    g=x.pt.g_lw
    tol<allowance && 10<=x.T<=1e4 && 10<=s.T<=1e4 || return false
    dose=X.lw_exposure(x.pt,a.dt)
    dose*max(x.E[g],s.E[g])*allowance<=tol &&
        abs(residual)<=min(tol*thermal,tol/dose)
end

function accepted(t,a,tol,allowance)
    t.score<=tol && return true
    t.score<=allowance && t.where[1]==14 || return false
    for k in eachindex(a), i in 1:N
        error=abs(t.raw[i,k]/t.scale[i,k])
        error<=tol && continue
        i==14 && weak_lw(a[k],t.states[k],t.raw[i,k],t.thermal[k],tol,allowance) || return false
    end
    true
end

# Near detailed balance the full Newton step can alternate between
# two different roundings of a net atomic line rate. Try a scalar
# bisection within a relative neighbourhood of sqrt(tol) so that
# second-order terms in smooth dependencies are of order tol. Keep
# the face powers fixed in this proposal, then rebuild the entire
# radiation field, columns, and all material balances before use.
function polish_groups(m,old,dt,a,t,tol)
    y=copy(t.y)
    for k in eachindex(y), g in 1:NG
        row=11+g
        scale=t.scale[row,k]
        value=t.raw[row,k]
        abs(value)<=tol*scale && continue
        E=y[k][row]
        tail=g==1 ? t.ir_lo[k]-old.ir_lo[k] : 0.
        function residual(e)
            s=local_state(a[k],t.c[k],setindex(y[k],e,row))
            s.raw[row]+t.div[g,k]+tail
        end
        l,r=E*(1-sqrt(tol)),E*(1+sqrt(tol))
        0<l<r<Inf || continue
        left,right=residual(l),residual(r)
        signbit(left)==signbit(right) && continue
        best=E
        while nextfloat(l)<r
            e=l+(r-l)/2
            v=residual(e)
            if abs(v)<abs(value)
                best,value=e,v
                abs(v)<=tol*scale && break
            end
            if signbit(v)==signbit(left)
                l=e
            else
                r=e
            end
        end
        y[k]=setindex(y[k],best,row)
    end
    y==t.y ? t : evaluate(m,old,dt,a,y;ir_lo=t.ir_lo)
end

function step(m,old,dt;tol=1e-8,limit=64,accelerated=true,allowance=0.,observer=identity,polish=false)
    @assert 0<=allowance<1
    @assert 0<dt<Inf && 0<tol<1 && all(>(0),old.E)
    a=forcing(m,old,dt)
    y=[SVector{N}(Cell.densities(a[k].trial.d)...,s.T,old.E[:,k]...) for (k,s) in enumerate(old.gas)]
    t=evaluate(m,old,dt,a,y)
    for iter in 0:limit
        k=t.where[2]
        observer((;iter,t.score,t.merit,row=t.where[1],k,E=t.states[k].E[3],
            residual=t.raw[14,k],thermal=t.thermal[k],
            other=maximum(i->i[1]==14 ? 0. : abs(t.raw[i]/t.scale[i]),CartesianIndices(t.raw))))
        if accepted(t,a,tol,allowance)
            gas=map(enumerate(t.states)) do (k,s)
                before=old.gas[k]
                (;before.rho,s.T,s.energy,s.pressure,z=TR.inventory(s.d,s.ions),before.totals)
            end
            return (;state=(;gas,E=hcat(getproperty.(t.states,:E)...),t.F,t.ir_lo),iter,t)
        end
        iter==limit && break
        change=correction(blocks(m,old,dt,a,t,accelerated))
        factor=1.
        while true
            ir_lo=copy(t.ir_lo)
            candidate=[update(v,view(change,:,k),factor,accelerated,ir_lo,k) for (k,v) in enumerate(t.y)]
            candidate==t.y && ir_lo==t.ir_lo && error("No representable descent at $(t.where), $(t.score)")
            if all(v->all(x->0<x<Inf,v),candidate)
                trial=evaluate(m,old,dt,a,candidate;ir_lo)
                if polish && factor==1. && !accepted(trial,a,tol,allowance) &&
                        all(i->abs(trial.raw[i]/trial.scale[i])<=tol,CartesianIndices((11,length(a))))
                    better=polish_groups(m,old,dt,a,trial,tol)
                    better.merit<trial.merit && (trial=better)
                end
                if (accelerated ? trial.merit<t.merit : trial.score<t.score) || trial.score<=tol
                    t=trial
                    break
                end
            end
            factor/=2
        end
    end
    error("Unresolved transport at $(t.where), $(t.score)")
end
end
