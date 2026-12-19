# Frozen-state consistency check for outward and inward radiation transport.
# Measure the assembled energy flux through r=R/2 without a time step.
include("background_balance.jl")
using Titan.Residuals: _resid_ws
using Titan.MeshMotion: vanleer_face

function smooth_transport(n,v)
    # Use an isothermal, optically thin sphere to keep the closure isotropic.
    # The imposed E profile tests transport alone. F is zero throughout.
    (;st,cfg,bc,E,radius) = bath_state(n,1e-8,0.,false)
    for k in 1:n
        a,b = st.r[k]/radius,st.r[k+1]/radius
        st.E[1,k] = E*(1+(3/5)*(b^5-a^5)/(b^3-a^3))
    end
    j = 1+n÷2
    st.r[j] == radius/2 || error("Expected central test face")
    L = EqLayout(cfg)
    δ = zeros(L.neqn*(n+1))
    dt = radius/C_LIGHT
    function rows(speed)
        st.u[j] = speed
        R = similar(δ)
        residual!(R,δ,st,build_old_stage(st,cfg),compute_scales(st,cfg;dt),cfg,bc,L,dt,1.)
        R[idx_E(L,1):L.neqn:n*L.neqn]
    end
    static = rows(0.)
    moving = rows(v)
    w = _resid_ws(Float64,st.nz,L.ng,L.ns,st.nnuc)
    scale = 4π*st.r[j]^2*v*E
    profile = (moving-static)/scale
    # Only one interior face moves. The paired changes must cancel,
    # allowing for rounding in both source subtractions and divisions.
    bound = 16eps(max(abs(scale),maximum(abs,static),maximum(abs,moving)))/abs(scale)
    abs(sum(profile)) <= bound || error("Unbalanced face work")
    all(i->i in (j-1,j) || iszero(profile[i]),1:n) || error("Nonlocal perturbation")
    transport = profile[j-1]
    advected = vanleer_face(view(st.E,1,:),st.r,w.rcθ,v,j,n)/E
    # For constant f=1/3, a face pressure reconstructed from the same
    # upwind value would give this flux. It is a prediction, not a solve.
    shared = (4/3)*advected
    exact = (4/3)*(1+0.5^2)
    anisotropy = maximum(abs.(w.f_edd .- 1/3))
    (;n,v,exact,transport,error=transport-exact,shared,shared_error=shared-exact,
      anisotropy,imbalance=sum(profile),bound)
end

function main(file)
    ispath(file) && error("Use new output")
    open(file,"w") do io
        for v in (-1e5,1e5), n in (8,16,32,64,128,256)
            row = smooth_transport(n,v)
            all(isfinite,values(row)) || error("Nonfinite flux")
            position(io)==0 && println(io,join(keys(row),","))
            println(io,join(values(row),","))
        end
    end
end

abspath(PROGRAM_FILE)==(@__FILE__) && main(only(ARGS))
