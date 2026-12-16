"""Local quadrature of the existing LW shield for a uniform incident slab."""
module LWShellMean
import Titan.AtomicData: h2_lw_shield
using Titan.Constants: K_BOLTZ, M_H

# The two contributions need not have the same derivative type. Keep the
# trial density in the local increment, even when the outer column is fixed.
struct Column{S,T}
    outer::S
    local_column::T
end

function h2_lw_shield(path::Column,T)
    N,dN=path.outer,path.local_column
    N>=0 && dN>0 && 10<=T<=1e4 || throw(DomainError((N,dN,T),
        "Expected a positive molecular slab in the shielding temperature range"))
    b=sqrt(K_BOLTZ*T/M_H)*1e-5
    x,dx=N/5e14,dN/5e14
    a=8.5e-4
    u=sqrt(1+x)
    du=dx/(sqrt(1+x+dx)+u)
    # Integrated tails of the power and exponential terms, in units
    # of 5e14 cm⁻². Compute their losses without subtracting close tails.
    p=0.965*10*b*(1+x/b)^(-0.1)
    q=0.035*2/a*exp(-a*u)
    (-p*expm1(-0.1*log1p(dx/(b+x)))-q*expm1(-a*du))/dx
end

end
