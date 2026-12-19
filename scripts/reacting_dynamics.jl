"""Lagrangian spherical momentum and pressure work for the finite
primordial inventory. Closed mass shells with an imposed exterior speed
and a supplied radiation field. Gas pressure, tensor viscosity, gas
gravity and the static halo enter the face equations.
"""
module ReactingDynamics
import ..ReactingFlow as Flow
import ..ReactingShells as RS
import ..MolecularInventory as MI
using Titan.Gravity: halo_mass
using Titan.Constants: G_NEWTON
using Titan.Residuals: av_stress
using LinearAlgebra: Tridiagonal

struct MomentumFailure <: Exception
    reason::String
    error::Float64
    row::Int
end
failure(reason,t)=MomentumFailure(reason,t.error,1+argmax(abs.(t.residual)./t.scale))

# A supplied Eulerian profile is constant in each source volume. Integrate
# in radius cubed, so conservation also holds when a moving shell spans
# many source shells. Do not extrapolate beyond the supplied cloud.
struct RadiationProfile
    r::Vector{Float64}
    E::Matrix{Float64}
    function RadiationProfile(r,E)
        length(r)==size(E,2)+1 && first(r)==0 && all(diff(r).>0) &&
            isfinite(last(r)) && all(x->0<=x<Inf,E) || throw(ArgumentError("Invalid radiation profile"))
        new(r,E)
    end
end

incident(field,a,b)=field
function incident(field::RadiationProfile,a,b)
    (;r,E)=field
    0<=a<b<=last(r) || throw(ArgumentError("Outside radiation profile"))
    i=searchsortedlast(r,a)
    j=searchsortedfirst(r,b)-1
    i==j && return E[:,i]
    total=zeros(size(E,1))
    for k in i:j
        volume=RS.volume(max(a,r[k]),min(b,r[k+1]))
        @views total .+= volume .* E[:,k]
    end
    total ./= RS.volume(a,b)
end

# For a trial pair of end velocities, return signed momentum impulses
# (per mass only after assembling faces) and the corresponding gas work.
function deformation(model,old,k,ul,ur,dt)
    m=model.mass[k]
    s=old.gas[k]
    l,r=old.r[k],old.r[k+1]
    vl=(old.u[k]+ul)/2
    vr=(old.u[k+1]+ur)/2
    a=l+vl*dt
    b=r+vr*dt
    0<=a<b<Inf || throw(ArgumentError("Shell crossing"))
    rho=m/RS.volume(a,b)
    L,R=(l+a)/2,(r+b)/2
    left,right=RS.area(l,a),RS.area(r,b)
    # The tensor law is evaluated at midpoint geometry. Its linear
    # sound-speed coefficient is zero for this experiment.
    q,_,_=av_stress(model.hydro,L,R,vl,vr,k==1 ? vr/R : vl/L,
        (s.rho+rho)/2,0.,4π*L^2,4π*R^2,RS.volume(L,R),true)
    stress=4π*((L+R)/2)^3*q
    lo=k==1 ? 0. : stress/L
    hi=k==length(model.mass) ? 4π*R^2*q : stress/R
    heat=dt*(lo*vl-hi*vr)
    # Use the same velocity and area products here and in momentum.
    # Subtracting rounded radii loses work on the outer, slow shells.
    dv=dt*(right*vr-left*vl)/m
    (;a,b,vl,vr,left,right,lo,hi,heat,dv,rho)
end

function shell(model,old,k,ul,ur,field,column,dt)
    x=model.cells[k]
    m=model.mass[k]
    s=old.gas[k]
    (;a,b,vl,vr,left,right,lo,hi,heat,dv,rho)=deformation(model,old,k,ul,ur,dt)
    # Signed outward line power per gram, held during one momentum solve.
    energy=s.energy+heat/m
    if hasproperty(model,:loss)
        energy-=dt*model.loss[k]
    end
    h=(;mass=m,weight=m,energy,dv,rho,
        z=s.z*(rho/s.rho),s.totals)
    local_x=merge(x,(interval=(dt,column[4],b-a),))
    cell=Flow.advance(local_x,s,h,incident(field,a,b),column,dt,nothing)
    p=(s.pressure+cell.state.pressure)/2
    (;a,b,vl,vr,left=left*p+lo,right=right*p+hi,p,lo,hi,heat,dv,
      gas=cell.state,cell.defect,cell.iterations,cell.retried,cell.neighbours)
end

function gravity(model,j,r,a)
    mid=(r+a)/2
    G_NEWTON*(model.enclosed[j]/r/a + halo_mass(model.halo,mid)/mid^2)
end

function evaluate(model,old,u,fields,dt,prior=nothing)
    n=length(old.gas)
    zones=similar(old.gas)
    r=similar(u)
    r[1]=0.
    above=fill((0.,0.,0.,0.),n)
    # Radiation columns make this a directed solve, from outside in.
    # All four columns use the actual deformed shell thickness.
    function update(k)
        same=prior!==nothing && prior.u[k]===u[k] && prior.u[k+1]===u[k+1] &&
             prior.above[k]===above[k]
        t=same ? prior.shells[k] : shell(model,old,k,u[k],u[k+1],fields[k],above[k],dt)
        r[k+1]=t.b
        zones[k]=t.gas
        z=t.gas.z
        if k>1
            above[k-1]=above[k] .+ (t.b-t.a) .* (z[1],z[8],z[9],z[3])
        end
        t
    end
    shells=reverse(map(update,n:-1:1))
    residual=zeros(n-1)
    scale=similar(residual)
    for j in 2:n
        a,b=shells[j-1],shells[j]
        g=gravity(model,j,old.r[j],r[j])
        mu=model.dual[j-1]
        residual[j-1]=u[j]-old.u[j]-dt*((a.right-b.left)/mu-g)
        scale[j-1]=abs(u[j])+abs(old.u[j])+dt*(g+(abs(a.right)+abs(b.left))/mu)
    end
    error=maximum(abs.(residual)./scale)
    (;gas=zones,u,r,shells,above,error,residual,scale)
end

# Differentiate each shell's two tractions with respect to both face
# velocities. Overlying columns are fixed only for this tridiagonal
# approximation. Every residual uses the updated full columns.
function probe(model,old,k,ul,ur,field,column,dt,h,left)
    shifted(d)=shell(model,old,k,left ? ul+d : ul,left ? ur : ur+d,field,column,dt)
    try
        return shifted(h), h
    catch err
        # A local solve can stagnate at one displaced velocity. The
        # opposite one-sided derivative has the same truncation order.
        err isa MI.NoConvergence || rethrow()
        return shifted(-h), -h
    end
end

function tangent(model,old,t,fields,dt)
    n=length(old.gas)
    d=ones(n-1)
    lower=zeros(n-2)
    upper=zeros(n-2)
    for k in 1:n
        a=t.shells[k]
        # Resolve a relative shell-width perturbation without imposing
        # a large artificial shock in slow zones far outside the core.
        # Use Titan's sound-speed scale for the velocity derivative.
        sound=sqrt((5/3)*a.gas.pressure/a.gas.rho)
        h=sqrt(eps())*min((a.b-a.a)/dt,sound)
        ul,ur=t.u[k],t.u[k+1]
        if k>1
            b,δ=probe(model,old,k,ul,ur,fields[k],t.above[k],dt,h,true)
            d[k-1]+=dt*(b.left-a.left)/δ/model.dual[k-1]
            d[k-1]+=dt*(gravity(model,k,old.r[k],b.a)-gravity(model,k,old.r[k],a.a))/δ
            k<n && (lower[k-1]=-dt*(b.right-a.right)/δ/model.dual[k])
        end
        if k<n
            b,δ=probe(model,old,k,ul,ur,fields[k],t.above[k],dt,h,false)
            d[k]-=dt*(b.right-a.right)/δ/model.dual[k]
            k>1 && (upper[k-1]=dt*(b.left-a.left)/δ/model.dual[k-1])
        end
    end
    Tridiagonal(lower,d,upper)
end

function step(model,old,fields,dt;maxiter=32)
    n=length(model.mass)
    @assert model.hydro.cq1==0 && model.hydro.gravity==:newtonian && !model.hydro.hydrostatic
    @assert n>=2 && n==length(old.gas)==length(fields) && 0<dt<Inf
    @assert iszero(old.r[1]) && iszero(old.u[1]) && old.u[end]==model.outer
    t=evaluate(model,old,copy(old.u),fields,dt)
    jac=nothing
    builds=0
    tol=256eps()
    for iter in 0:maxiter
        t.error<=tol && return (;state=(;t.gas,t.r,t.u),t.shells,t.error,iter,builds)
        iter==maxiter && break
        fresh=isnothing(jac)
        if fresh
            jac=tangent(model,old,t,fields,dt)
            builds+=1
        end
        correction=jac \ t.residual
        all(isfinite,correction) || error("Invalid velocity correction")
        factor=1.
        while true
            u=copy(t.u)
            u[2:end-1].-=factor.*correction
            if u!=t.u
                next=try
                    evaluate(model,old,u,fields,dt,t)
                catch err
                    err isa MI.NoConvergence || rethrow()
                    nothing
                end
                if next!==nothing && next.error<t.error
                    # Retain the chord only while the observed contraction
                    # can reach the requested residual in the remaining work.
                    remaining=maxiter-iter-1
                    next.error*(next.error/t.error)^remaining>tol && (jac=nothing)
                    t=next
                    break
                end
            end
            if !fresh
                jac=nothing
                break
            end
            u==t.u && throw(failure("no representable descent",t))
            factor/=2
        end
    end
    throw(failure("iteration limit",t))
end
end
