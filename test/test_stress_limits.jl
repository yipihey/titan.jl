# Independent isentropes for an ideal monatomic gas. A thermal photon
# component changes the entropy. A uniform, uncoupled one cannot do so.
using Test
using Titan.Constants: A_RAD
using Titan.TDC: blob_sup
using Titan.LinearResponse: lresp_frozen

# h = log(rho/rho0), y = log(T/T0), b = P_rad,0 / P_gas,0.
# Entropy in units of the specific gas constant, relative to the origin.
entropy(h,y,b) = 1.5y-h+4b*expm1(3y-h)
function isentrope(h,b)
    # Bracket the gas and radiation adiabats. Stop at floating-point
    # adjacency, independent of residue cancellation in the two terms.
    lo,hi = minmax(h/3,2h/3)
    while true
        y = (lo+hi)/2
        (y==lo || y==hi) && return y
        if entropy(h,y,b)>0
            hi = y
        else
            lo = y
        end
    end
end

function state(h,y,b)
    T0 = 1.e4
    rho,T = exp(h),T0*exp(y)
    R = iszero(b) ? 1. : A_RAD*T0^3/(3b)
    p = R*rho*T
    d = (;ρ=rho,T,p,dp=[R*T,R*rho,0.],du=[0.,1.5R,0.],
          dS=reshape([0.,0.,-1.],1,3))
    lresp_frozen(d;include_rad=!iszero(b))
end

function numerator(h,a,z;offset=0.)
    dp = log((z.P+offset)/(a.P+offset))
    delta = (a.del+z.del)/2
    sup,_ = blob_sup(dp,h,(a.gam1+z.gam1)/2,delta,1.)
    delta*sup
end

@testset "Adiabatic pressure limits" begin
    for b in (0.,0.01,1.,100.,1.e6)
        a = state(0.,0.,b)
        # Evaluate the analytic first law independently of the solver EOS.
        gamma = (1+(1+4b)^2/(1.5+12b))/(1+b)
        @test a.gam1 ≈ gamma rtol=16eps()
        for h in (-0.125,-0.0625,0.0625,0.125)
            y = isentrope(h,b)
            z = state(h,y,b)
            @test abs(entropy(h,y,b)) <= 16eps()*(1+b)*abs(h)
            # Endpoint averaging incurs cubic truncation in a varying
            # index. Compare against 2x finer sampling on the same adiabat.
            err = numerator(h,a,z)
            mid = state(h/2,isentrope(h/2,b),b)
            sub = numerator(h/2,a,mid)+numerator(h/2,mid,z)
            @test abs(sub) <= abs(err)/2 + 32eps()
            @test numerator(h,a,state(h,y+abs(h)/4,b)) < 0
            @test numerator(h,a,state(h,y-abs(h)/4,b)) > 0
        end
    end
end

@testset "Uniform transparent stress isolates the pressure normalization" begin
    # A negative h with an outward entropy decrease. Repeat toward
    # zero spacing to distinguish a normalization error from truncation.
    a = state(0.,0.,0.)
    for h in (-1/8,-1/32,-1/128,-1/512)
        z = state(h,2h/3-abs(h)/4,0.)
        n = numerator(h,a,z)
        @test n ≈ (3/20)*abs(h) atol=8eps()
        for b in (1.,1.e3)
            # Injecting the offset only into the ambient pressures flips
            # the sign. No force, EOS or adiabatic derivative has changed.
            shifted = numerator(h,a,z;offset=b*a.P)
            @test shifted < 0
            # log(b + exp(x)) has second derivative <= 1/4.
            # Here x = (5/3+1/4)h. Bound Taylor error after dividing
            # by (5/3)h, with log and ratio roundoff amplified by 1/h.
            bound = (5/3+1/4)^2*abs(h)/(8*(5/3))+8eps()/abs(h)
            @test abs(shifted/h-(1-1.15/(1+b))) <= bound
        end
    end
end
