# Scan both sides of the pure H benchmark without replacing negative
# pressure derivatives by a sound-speed floor.
include("ion_published.jl")

function hold_ion(r,model,volumes,y,h)
    # A common state with H₂⁺ held at its *equilibrium* abundance.
    # Relax the other coordinates, keeping charge and H conserved.
    function sample(t,d)
        v=shifted(r,r.T*exp(t),r.rho*exp(d),0.)
        a=IE.solve(v,model;volumes,fixed_mp=true,fixed_T=true,initial=y.x,tol=1e-12)
        IE.material(a.x,v,model,volumes)
    end
    c,b=sample(h,0.),sample(-h,0.)
    thermal=(c.p-b.p)/(2h*y.p)
    heat=(c.u-b.u)*r.rho/(2h*r.nH_tot*K_BOLTZ*r.T)
    compression=(sample(0.,h).p-sample(0.,-h).p)/(2h*y.p)
    compression+thermal^2*y.p/(heat*r.nH_tot*K_BOLTZ*r.T)
end

function constrained(r,model,volumes,y)
    f=x->IE.potential(x,r,model,volumes)
    H=IE.ForwardDiff.hessian(f,y.x)
    # Eliminate the composition by a Schur complement. Only the
    # composition coordinates 1:3 can respond when H₂⁺ is held.
    a=H[1:3,7:8]
    B=H[7:8,7:8]-a'*(H[1:3,1:3]\a)
    scale=r.nH_tot*K_BOLTZ*r.T
    held_cv=y.u*r.rho/scale-B[1,1]  # reference u=0 in this scan
    held_rho=1+B[2,2]*scale/y.p
    held_T=1+B[2,1]*scale/y.p
    held_gamma=held_rho+held_T^2*y.p/(scale*held_cv)
    held_fd=hold_ion(r,model,volumes,y,2.5e-5)
    (;held_cv,held_rho,held_T,held_gamma,held_fd)
end

function scan_isochores(levels,table,out)
    model=published(table,levels)
    @assert !ispath(out)
    # Work in mass density, reporting the equivalent r_s used by PIMC.
    for rs in (2.6,3.,4.), volumes in (nothing,ion_volumes())
        rho=3*M_H/(4π*(rs*A_BOHR)^3)
        for T in 12500.:125.:22500.
            r=pure_input(rho,T,0.)
            id=(;rs,T,dissolve=!isnothing(volumes))
            y=try
                IE.solve(r,model;volumes,fixed_T=true)
            catch e
                @error "Isothermal solve failed" id
                rethrow()
            end
            # Confirm the adiabatic sign by perturbing the actual
            # gas energy and repeating the entire chemical solve.
            fd=differences(r,model,volumes,y,2.5e-5)
            held=constrained(r,model,volumes,y)
            Experiment.append_row(out,(;id...,P=y.p,H2p=2y.gas.mp,
                y.cv,y.chi_T,y.chi_rho,y.gamma,y.err,fd.chi_rho_fd,fd.gamma_fd,held...))
        end
    end
end
abspath(PROGRAM_FILE)==(@__FILE__) && scan_isochores(ARGS...)
