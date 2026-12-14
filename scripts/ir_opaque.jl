# Inspect one assembled flux equation in two prescribed grey atmospheres.
# Called against both the archived and trial solver projects.
include("background_balance.jl")
import Titan.TimeRays as Rays

function opaque_probe(n,tau_cell,speed)
    n>=4 && iseven(n) && tau_cell>0 || error("Expected a midpoint face and positive depth")
    tau = n*tau_cell
    (;st,cfg,bc,E,radius) = bath_state(n,tau,speed,false;transient_ir=true)
    k = n÷2
    j = k+1
    L = EqLayout(cfg)
    dt = radius/C_LIGHT
    if iszero(speed)
        # S/E = 2 - (r/R)^2 with exact spherical volume means.
        r = st.r./radius
        profile = 2 .- (3/5).*diff(r.^5)./diff(r.^3)
        st.T .*= profile.^0.25
        st.E[1,:] .= E.*profile
        grid = Rays.disk(st.r)
        old = Rays.isotropic(grid,st.E[1,:].-E)
        st.ir_history[:,1] .= old.inward
        st.ir_history[:,2] .= old.outward
    end
    # Fixed old/new flux eliminates the temporal first moment term.
    # Evaluate the scalar row at zero and at a trial face flux. With
    # gas at rest this row is affine for the given material state.
    # With motion use only its zero-flux defect, scaled by a local
    # flux response. No stationarity assumed for the energy equation.
    scale = iszero(speed) ? C_LIGHT*E/(3tau) : (4/3)*st.u[j]*E
    function row(flux)
        st.F[1,j] = flux
        delta = zeros(L.neqn*(n+1))
        R = similar(delta)
        residual!(R,delta,st,build_old_stage(st,cfg),compute_scales(st,cfg;dt),
                  cfg,bc,L,dt,1.)
        R[k*L.neqn+idx_F(L,1)]
    end
    a,b = row(0.),row(scale)
    response = -a/(b-a)
    isfinite(response) || error("Unresolved flux equation response")
    (;n,tau_cell,speed,scale,response)
end

if abspath(PROGRAM_FILE)==(@__FILE__)
    println("n,tau_cell,speed,scale,response")
    for v in (0.,-1.e5,1.e5), tau in (0.01,0.5,1.,8.,64.,65536.,1.e10), n in (16,32,64,128)
        println(join(values(opaque_probe(n,tau,v)),','))
    end
end
