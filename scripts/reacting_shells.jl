"""Closed-mass, moving central shells for pressure-work verification.
One free face. The exterior trajectory and radiation are prescribed.
"""
module ReactingShells

import ..PrimordialTR as TR
import ..PrimordialCell as Cell
using Titan.Constants: G_NEWTON
using Titan.MeshMotion: zone_volume

volume(a,b)=zone_volume(a,b,true)
area(a,b)=(4π/3)*(a*a+a*b+b*b)

# The shell inventory is stored per unit volume. Move the input to
# the new volume before backward Euler so that each difference is
# (N_new - N_old)/(V_new dt), including both eliminated ions.
function advance(base,old,a,b,field,column,dt)
    (;mass,x)=base
    0<=a<b<Inf && 0<dt<Inf && mass>0 || throw(ArgumentError("Invalid shell"))
    rho=mass/volume(a,b)
    ratio=rho/x.rho
    d=merge(x.d,(nH_tot=x.d.nH_tot*ratio,nD_tot=x.d.nD_tot*ratio,nHe_tot=x.d.nHe_tot*ratio))
    z=old.z*(rho/old.rho)
    cols=column[1:3]
    trial=merge(x,(;rho,d=TR.material(d,z),T=old.T,E=field,interval=(dt,column[4],b-a)))
    Cell.validate(trial,cols,TR.ion_pair(z),64eps())
    dv=(old.rho-rho)/old.rho/rho
    target=Cell.PressureWork(old.energy,base.nn*ratio,old.pressure,dv)
    part=TR.stage(trial,cols,z,z,dt,field,64eps();retry_from=z,target)
    (;T,energy,pressure)=part.result
    pressure>0 || error("Nonpositive pressure")
    state=(;rho,T,energy,pressure,z=part.z)
    (;part,state,mean=(old.pressure+pressure)/2)
end

function solve_at(base,old,outer,forcing,dt,r)
    0<r<outer<base.halo_radius || throw(ArgumentError("Outside nested shell or halo core"))
    first,second,column=forcing(r,outer)
    right=advance(base.right,old.right,r,outer,second,column,dt)
    z=right.state.z
    above=column .+ (outer-r) .* (z[1],z[8],z[9],z[3])
    left=advance(base.left,old.left,0.,r,first,above,dt)
    # Discrete gradients of the shell volume and gravitational
    # potential. The static halo core has constant density.
    mu=(base.left.mass+base.right.mass)/2
    gravity=G_NEWTON*(base.left.mass/old.r/r+(4π/3)*base.halo_density*(old.r+r)/2)
    weight=area(old.r,r)/mu
    pressure=weight*(left.mean-right.mean)
    (;r,outer,left,right,gravity,pressure,scale=gravity+weight*(left.mean+right.mean))
end

# Solve the one mechanical unknown by a secant iteration. Each evaluation
# recomputes the whole implicit reaction and pressure work problem.
function step(base,old,outer,forcing,dt)
    u=previous=old.u
    last=0.
    for iter in 1:32
        r=old.r+dt*((old.u+u)/2)
        a=solve_at(base,old,outer,forcing,dt,r)
        defect=(u-old.u)-dt*(a.pressure-a.gravity)
        # Allow for rounding of each pressure before subtraction, the
        # chemical Newton tolerance and velocity storage.
        scale=dt*a.scale+abs(u)+abs(old.u)
        if abs(defect)<=256eps()*scale
            state=(;r,u,outer,left=a.left.state,right=a.right.state)
            return (;state,a,iter,defect,scale)
        end
        # A full explicit pressure kick can cross a shell when dt exceeds
        # the sound crossing time. Seed the secant with a nearby radius
        # instead. sqrt(eps) balances roundoff and first-order truncation
        # of this one-sided derivative. No perturbed state is accepted.
        correction=iter==1 ? 2sqrt(eps())*r/dt : defect*((u-previous)/(defect-last))
        isfinite(correction) || error("Degenerate pressure iteration")
        previous,last,u=u,defect,u-correction
    end
    error("Unresolved pressure work")
end

end
