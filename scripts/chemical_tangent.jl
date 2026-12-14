using Titan.Constants: A_RAD
using LinearAlgebra: I, opnorm, dot

function weighted_inputs(d,rad_wt)
    rho,T,p = BigFloat.((d.ρ,d.T,d.p))
    dp,du,dS = BigFloat.(d.dp),BigFloat.(d.du),BigFloat.(d.dS)
    # Comparison with a prescribed trapped fraction. Its value is
    # held fixed during differentiation as in the archived branch.
    if !iszero(rad_wt)
        E = BigFloat(rad_wt)*BigFloat(A_RAD)*T^4
        p += E/3
        dp[2] += 4E/(3T)
        du[1] -= E/rho^2
        du[2] += 4E/(rho*T)
    end
    dp[1]>0 && size(dS)==(length(dp)-2,length(dp)) || error("Invalid gas derivatives")
    (;rho,T,p,dp,du,dS)
end

# Eliminate density under fixed pressure. For theta = delta ln T
# the species perturbation satisfies x' = J*x + b*theta. The specific
# enthalpy perturbation divided by T is cp0*theta + h'x.
function gas_tangent(d;rad_wt=0)
    (;rho,T,p,dp,du,dS) = weighted_inputs(d,rad_wt)
    a = -dp[2:end]/dp[1]
    q = du[1]-p/rho^2
    v = du[2:end]+q*a
    B = dS[:,2:end]+dS[:,1]*transpose(a)
    (;J=B[:,2:end],b=T*B[:,1],cp0=v[1],h=v[2:end]/T,
      delta0=-T*a[1]/rho,expansion=-a[2:end]/rho)
end

# Instead prescribe a logarithmic density perturbation and eliminate
# temperature with de = P dln(rho)/rho. This is a tangent about each
# recorded state, with chemical memory in the species perturbations.
function compression_tangent(d;rad_wt=0)
    (;rho,p,dp,du,dS) = weighted_inputs(d,rad_wt)
    du[2]>0 || error("Invalid fixed-composition heat capacity")
    t = (p/rho-rho*du[1])/du[2]
    tx = -du[3:end]/du[2]
    J = dS[:,3:end]+dS[:,2]*transpose(tx)
    b = rho*dS[:,1]+t*dS[:,2]
    (;J,b,gamma0=(rho*dp[1]+t*dp[2])/p,pressure=(dp[3:end]+dp[2]*tx)/p)
end

# Block exponential columns represent an initial perturbation, a constant
# temperature forcing, and a ramp from zero to one in this subinterval.
function advance_matrix(J,b,dt,order=24)
    n = length(b)
    dt>0 && size(J)==(n,n) || error("Bad subinterval")
    A = zeros(BigFloat,n+2,n+2)
    A[1:n,1:n] = dt*J
    A[1:n,n+1] = dt*b
    A[n+1,n+2] = 1
    # An infinity norm below 1/4 bounds the local Taylor tail at degree
    # 24 by exp(1/4)*(1/4)^25/25!. Check the effect of repeated squaring.
    scale = max(0,ceil(Int,log2(opnorm(A,Inf)))+2)
    A .*= BigFloat(2)^(-scale)
    E = Matrix{BigFloat}(I,n+2,n+2)
    for i in order:-1:1
        E = I+(A*E)/i
    end
    for _ in 1:scale
        E = E*E
    end
    (;prop=E[1:n,1:n],constant=E[1:n,n+1],ramp=E[1:n,n+2])
end

# The ramp begins at t=0. Store x normalized by the forcing at each
# endpoint, so a newly chosen stop time never changes earlier results.
function interval(a,b,t0,t1,old,count,order=24)
    t1>t0>=0 && count>0 || error("Expected increasing time and positive refinement")
    dt = (BigFloat(t1)-t0)/count
    constant = old.constant
    ramp = old.ramp*(BigFloat(t0)/t1)
    for i in 1:count
        w = BigFloat(2i-1)/(2count)
        J = (1-w)*a.J+w*b.J
        v = (1-w)*a.b+w*b.b
        e = advance_matrix(J,v,dt,order)
        constant = e.prop*constant+e.constant
        ramp = e.prop*ramp+((t0+(i-1)*dt)*e.constant+dt*e.ramp)/t1
    end
    (;constant,ramp)
end
