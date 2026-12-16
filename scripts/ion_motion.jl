"""Lagrangian momentum and radiation hydrodynamics for the finite inventory experiments."""
module IonMotion
import ..ReactingDynamics as Dyn
import ..IonTransport as RT
import ..PrimordialTR as TR
using ..MolecularInventory: kinetic_proposal
using Titan.MultigroupRad: planck_dB_group_fracs!, interface_chi
using Titan.Constants: A_RAD,C_LIGHT
using LinearAlgebra, SparseArrays, StaticArrays, ForwardDiff

const N=RT.N
const B=N+1

struct NoDescent <: Exception
    reason::Symbol
    index::CartesianIndex{2}
    score::Float64
end

function model(hydro,continuum)
    @assert hydro.hydro.cq1==0 && hydro.hydro.gravity==:newtonian && !hydro.hydro.hydrostatic
    dipole=zeros(RT.NG)
    rad=continuum.rad
    planck_dB_group_fracs!(dipole,rad.t_cmb,RT.NG,rad.edges_ev)
    dipole .*= (4/3)*A_RAD*rad.t_cmb^4
    merge(continuum,hydro,(;dipole))
end

function mesh(base,old,dt,u)
    n=length(base.mass)
    motion=[Dyn.deformation(base,old,k,u[k],u[k+1],dt) for k in 1:n]
    r=[0.;getproperty.(motion,:b)]
    v=(old.u.+u)./2
    area=[0.;getproperty.(motion,:right)]
    rho=getproperty.(motion,:rho)
    volume=base.mass./rho
    cells=map(1:n) do k
        x=base.cells[k]
        H,D,He,_=old.gas[k].totals*rho[k]
        d=merge(x.d,(nH_tot=H,nD_tot=D,nHe_tot=He))
        merge(x,(;d,rho=rho[k]))
    end
    merge(base,(;r,v,area,motion,rho,volume,cells,width=diff(r)))
end

function assemble(m,old,dt,u,a,t)
    n=length(m.cells)
    residual=zeros(n)
    scale=ones(n)
    pressure=[(s.pressure+old.gas[k].pressure)/2 for (k,s) in enumerate(t.states)]
    for k in 1:n-1
        j=k+1
        left=m.area[j]*pressure[k]+m.motion[k].hi
        right=m.area[j]*pressure[j]+m.motion[j].lo
        grav=Dyn.gravity(m,j,old.r[j],m.r[j])
        rad=t.motion.accel[j]
        residual[k]=u[j]-old.u[j]-dt*((left-right)/m.dual[k]-grav+rad)
        scale[k]=abs(u[j])+abs(old.u[j])+dt*((abs(left)+abs(right))/m.dual[k]+grav+abs(rad))
    end
    force,face=findmax(abs.(residual./scale))
    score=max(t.score,force)
    where=force>t.score ? CartesianIndex(B,face) : t.where
    (;m,u,a,t,residual,scale,score,force,where,merit=max(t.merit,force))
end

function trial(base,old,dt,u,y,lo,rho;fixed=nothing,columns=nothing)
    m=mesh(base,old,dt,u)
    a=RT.forcing(m,old,dt)
    # Newton concentrations follow the mass coordinate as the shell
    # volumes change. The residual always sees physical concentrations.
    guess=[SVector{N}(ntuple(j->j<=10 ? y[k][j]*(m.rho[k]/rho[k]) : y[k][j],N)) for k in eachindex(y)]
    t=RT.evaluate(m,old,dt,a,guess;fixed,columns,ir_lo=lo)
    assemble(m,old,dt,u,a,t)
end

function balances(s,dt)
    raw=vcat(s.t.raw,transpose(s.residual))
    for k in eachindex(s.a)
        raw[10,k]=TR.helium_direction(s.t.states[k],s.a[k].history[10],dt).raw[10]
    end
    raw
end

# The velocity column changes both adjacent volumes. At fixed angular
# factors and exterior columns the longest dependence is a reconstructed
# work flux with a three-cell slope. Six disjoint sets cover that stencil.
function velocity_columns(base,old,dt,s,raw,add)
    (;m,u,t)=s
    n=length(s.a)
    for color in 1:min(6,n-1)
        v=copy(u)
        for k in color:6:n-1
            sound=sqrt((5/3)*s.t.states[k].pressure/m.rho[k])
            h=sqrt(eps())*min(sound,min(m.width[k],m.width[k+1])/dt)
            v[k+1]+=h
            v[k+1]!=u[k+1] || error("Unrepresentable velocity derivative")
        end
        displaced=trial(base,old,dt,v,t.y,t.ir_lo,m.rho;fixed=t.fac,columns=t.c)
        δ=balances(displaced,dt).-raw
        for k in color:6:n-1
            invh=1/(v[k+1]-u[k+1])
            for i in max(1,k-2):min(n,k+3), row in 1:B
                add(i,row,k,B,δ[row,i]*invh)
            end
        end
    end
end

# Specialize the insertion loop on the concrete matrix type once
# per block. Dynamic indexing here otherwise boxes individual entries.
function add_block!(add,k,j,block)
    for col in 1:N, row in 1:N
        add(k,row,j,col,block[row,col])
    end
end

# Use the established block Jacobian for the static exchange and flux
# part. Add the exact material derivatives of pressure and radiation
# acceleration. The matrix lags changes in the radiation work flux
# with respect to material variables, never in the nonlinear residual.
function tangent(base,old,dt,s)
    (;m,t,a)=s
    n=length(a)
    b=RT.blocks(m,old,dt,a,t,true)
    raw=vcat(b.raw,transpose(s.residual))
    scale=vcat(b.scale,transpose(s.scale))
    I=Int[]; J=Int[]; V=Float64[]
    function add(i,row,k,col,value)
        iszero(value) && return
        push!(I,(i-1)*B+row)
        push!(J,(k-1)*B+col)
        push!(V,value/scale[row,i])
    end
    for k in 1:n
        for j in max(1,k-1):min(k+1,n)
            block=j==k ? b.D[k] : j<k ? b.L[j] : b.U[k]
            add_block!(add,k,j,block)
        end
        k==n && continue
        j=k+1
        weight=dt*m.area[j]/(2m.dual[k])
        for col in 1:N
            add(k,B,k,col,-weight*b.J[k][end,col])
            add(k,B,j,col,weight*b.J[j][end,col])
        end
        for g in 1:RT.NG
            x=RT.edge(t.states,g,j)
            grad=ForwardDiff.gradient(x) do z
                chi=interface_chi(z[3],z[4],m.mass[k],m.mass[j],m.area[j],m.rad.slab_flux)
                chi*RT.flux(m,t.fac,old,dt,g,j,z)/C_LIGHT
            end
            for col in 1:N
                add(k,B,k,col,-dt*grad[3]*b.J[k][N+g,col])
                add(k,B,j,col,-dt*grad[4]*b.J[j][N+g,col])
            end
            add(k,B,k,11+g,-dt*grad[1]*x[1])
            add(k,B,j,11+g,-dt*grad[2]*x[2])
        end
    end
    add(n,B,n,B,1.)
    velocity_columns(base,old,dt,s,raw,add)
    sparse(I,J,V,B*n,B*n),vec(raw./scale)
end

function initial_trial(base,old,dt,seed)
    # A prior outer iteration can supply the initial guess. Storage,
    # the moving mesh and the chemistry history still start from old.
    y=[SVector{N}(g.z[1:10]...,g.T,seed.E[:,k]...) for (k,g) in enumerate(seed.gas)]
    trial(base,old,dt,copy(seed.u),y,seed.ir_lo,getproperty.(seed.gas,:rho))
end

# Hydrogen, charge, deuterium and helium are algebraic constraints.
# Use the inventory solver's 64-epsilon target. Leave another 64 for
# independent summation and converting between density and mass units.
function inventory_error(t)
    maximum(abs(t.raw[j,k]/t.scale[j,k]) for j in (1,2,5,8), k in axes(t.raw,2))
end

function step(base,old,dt;tol=1e-8,limit=64,observer=identity,polish=true,allowance=0.,seed=old)
    @assert iszero(old.r[1]) && iszero(old.u[1]) && old.u[end]==base.outer && 0<dt<Inf
    @assert 0<=allowance<1
    converged(x)=x.force<=tol && RT.accepted(x.t,x.a,tol,allowance) && inventory_error(x.t)<=64eps()
    s=initial_trial(base,old,dt,seed)
    for iter in 0:limit
        (;m,t,u,a)=s
        other=maximum(i->i[1]==14 ? 0. : abs(t.raw[i]/t.scale[i]),CartesianIndices(t.raw))
        observer((;iter,s.score,s.merit,s.force,row=s.where[1],k=s.where[2],u=u[2],T=t.states[1].T,other))
        if converged(s)
            gas=map(enumerate(t.states)) do (k,r)
                (;rho=m.rho[k],r.T,r.energy,r.pressure,z=TR.inventory(r.d,r.ions),old.gas[k].totals)
            end
            return (;state=(;gas,m.r,u,E=hcat(getproperty.(t.states,:E)...),t.F,t.ir_lo),iter,t,m,s.force)
        end
        iter==limit && break
        A,b=tangent(base,old,dt,s)
        change=reshape(A\b,B,:)
        all(isfinite,change) || error("Invalid moving correction")
        factor=1.
        while true
            v=copy(u)
            @views v[2:end-1].-=factor.*change[B,1:end-1]
            lo=copy(t.ir_lo)
            z=[RT.update(g,view(change,:,k),factor,true,lo,k) for (k,g) in enumerate(t.y)]
            z==t.y && lo==t.ir_lo && v==u && throw(NoDescent(:stalled,s.where,s.score))
            if all(g->all(x->0<x<Inf,g),z) && all(>(0.),diff(old.r.+dt.*((old.u.+v)./2)))
                next=kinetic_proposal(trial,base,old,dt,v,z,lo,m.rho)
                if isnothing(next)
                    factor/=2
                    continue
                end
                if polish && factor==1. && !converged(next) &&
                        all(i->abs(next.t.raw[i]/next.t.scale[i])<=tol,CartesianIndices((11,length(a))))
                    p=RT.polish_groups(next.m,old,dt,next.a,next.t,tol)
                    candidate=assemble(next.m,old,dt,v,next.a,p)
                    candidate.merit<next.merit && (next=candidate)
                end
                if iter==0 && seed!==old && factor==1. && next.merit>=s.merit
                    # The source update can change the balance of two
                    # nearly cancelling rates. Compare this predictor
                    # with a fresh start, before starting descent.
                    fresh=initial_trial(base,old,dt,old)
                    s=next.merit<fresh.merit ? next : fresh
                    break
                end
                if next.merit<s.merit || converged(next)
                    s=next
                    break
                end
            end
            factor/=2
        end
    end
    throw(NoDescent(:limit,s.where,s.score))
end
end
