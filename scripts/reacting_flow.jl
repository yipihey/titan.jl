"""Implicit finite-volume transport with the finite primordial inventory.

Fixed shell volumes, prescribed integrated mass fluxes (positive outward)
and radiation. Energy is relative to neutral H and D in all supplied
states. No nuclear reactions, diffusion or radiation energy exchange.
The outer inflow state is supplied by the caller. No inner boundary flow.
"""
module ReactingFlow
import ..PrimordialCell as Cell
import ..PrimordialTR as TR

# A line of cells with one donor per face has no directed cycles.
# Solve each donor before any cell receiving its material, including
# both donors at a converging flow. Zero flux needs no donor.
function ordering(f)
    n=length(f)-1
    n>0 && iszero(first(f)) && all(isfinite,f) || throw(ArgumentError("Invalid face fluxes"))
    order=Int[]
    # A donor can feed both neighbours. Mark it once in a forward
    # scan and reverse every inward run before visiting its sink.
    i=1
    while i<=n
        j=i
        while j<n && f[j+1]<0
            j+=1
        end
        append!(order,j:-1:i)
        i=j+1
    end
    order
end

function columns(states,width)
    c=(0.,0.,0.,0.)
    result=Vector{typeof(c)}(undef,length(states))
    for k in reverse(eachindex(states))
        result[k]=c
        z=states[k].z
        c=c .+ width[k] .* (z[1],z[8],z[9],z[3])
    end
    result
end

# A concentration z transported by a mass dm contributes dm*z/rho
# particles. Gas energy and the four nuclear reservoirs are specific
# quantities in the same mass sum. The advected volume gives div(u) V dt.
function inventory(s,m)
    (;counts=(m/s.rho)*s.z,energy=m*s.energy,totals=m*s.totals)
end

function history(old,m,fin,fout,donor_in,donor_out)
    left,right=max(fin,0.),max(-fout,0.)
    out=max(-fin,0.)+max(fout,0.)
    mass=m+fin-fout
    mass>0 && m>0 || throw(ArgumentError("Nonpositive shell mass"))
    rho=old.rho*(mass/m)
    a=inventory(old,m)
    b=inventory(donor_in,left)
    c=inventory(donor_out,right)
    # Move the implicit donor outflow to the storage side.
    # (M'+out)*Y' = M*Y + sum(in*Y_donor) + dt*M'*S'
    weight=mass+out
    z=(rho/weight)*(a.counts+b.counts+c.counts)
    totals=(a.totals+b.totals+c.totals)/weight
    energy=(a.energy+b.energy+c.energy)/weight
    dv=(out/rho-left/donor_in.rho-right/donor_out.rho)/weight
    (;mass,rho,z,totals,energy,dv,weight)
end

function advance(x,old,h,field,column,dt,imposed)
    (;rho,z,totals)=h
    H,D,He,nn=totals*rho
    d=merge(TR.material(x.d,z),(nH_tot=H,nD_tot=D,nHe_tot=He))
    tau=dt*(h.mass/h.weight)
    trial=merge(x,(;rho,d,T=old.T,E=field,interval=(tau,column[4],x.interval[3])))
    cols=column[1:3]
    Cell.validate(trial,cols,TR.ion_pair(z),64eps())
    # In the separate equal-energy comparison the caller specifies
    # the entire gas-energy history, including any boundary work.
    target=isnothing(imposed) ? Cell.PressureWork(h.energy,nn,old.pressure,h.dv,true) :
                                Cell.PressureWork(imposed,nn,0.,0.,true)
    a=TR.stage(trial,cols,z,z,tau,field,64eps();retry_from=z,target,adjacent=true,transport=true)
    (;T,energy,pressure)=a.result
    pressure>0 && minimum(a.z)>0 || error("Nonpositive material state")
    state=(;rho,T,energy,pressure,z=a.z,totals)
    (;state,defect=maximum(abs,a.result.defects),iterations=a.result.iter,retried=a.retried,a.result.neighbours)
end

function discrepancy(a,b)
    # Relative change in positive columns. Both zero at the outer face.
    maximum(x==y ? 0. : abs(x-y)/max(x,y) for (x,y) in zip(a,b))
end

function step(x,old,masses,flux,fields,boundary,dt;column_tol=64eps(),maxiter=32,reuse=true,
              prescribed_energy=nothing)
    n=length(old)
    length(x)==n==length(masses)==length(fields)==length(flux)-1 || throw(DimensionMismatch())
    if !isnothing(prescribed_energy)
        length(prescribed_energy)==n || throw(DimensionMismatch())
        all(isfinite,prescribed_energy) || throw(ArgumentError("Invalid gas energies"))
    end
    0<dt<Inf && 0<column_tol<1 || throw(ArgumentError("Invalid step or column tolerance"))
    order=ordering(flux)
    width=map(t->t.interval[3],x)
    above=columns(old,width)
    new=similar(old)
    defect=zeros(n)
    # Within a step only the donor histories and overlying columns
    # can change between passes. Reuse a solve only for identical inputs.
    saved=similar(old)
    previous=similar(above)
    iterations=retries=solves=neighbours=0
    for pass in 1:maxiter
        for k in order
            left=flux[k]>0 ? new[k-1] : old[k]
            right=flux[k+1]<0 ? (k==n ? boundary : new[k+1]) : old[k]
            same=pass>1 && reuse && above[k]===previous[k] &&
                (flux[k]<=0 || left===saved[k-1]) &&
                (k==n || flux[k+1]>=0 || right===saved[k+1])
            same && continue
            h=history(old[k],masses[k],flux[k],flux[k+1],left,right)
            a=try
                imposed=isnothing(prescribed_energy) ? nothing : prescribed_energy[k]
                advance(x[k],old[k],h,fields[k],above[k],dt,imposed)
            catch err
                @error "Failed reacting shell" k pass dt T=old[k].T
                rethrow()
            end
            new[k]=a.state
            solves+=1
            iterations+=a.iterations
            neighbours+=a.neighbours
            retries+=a.retried
            defect[k]=a.defect
        end
        next=columns(new,width)
        error=maximum(discrepancy.(above,next))
        error<=column_tol && return (;new,pass,error,defect,iterations,retries,solves,neighbours)
        reuse && copyto!(saved,new)
        previous=above
        above=next
    end
    throw(ErrorException("Unresolved transport and shielding columns"))
end

end
