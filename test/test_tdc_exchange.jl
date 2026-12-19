module TurbulentPowerTests
using Test, Titan, ForwardDiff
const t = Titan.TDC

# Check an interior dual volume by multiplying the speed equation by
# 2 M_stage w_stage. The two diffusive powers cancel analytically. Keep
# continuity, donor and time-centering defects even off the solution.
function power_terms(k,w,old,s,G,B,p,dt,m,F,pt)
    mass(x) = (x[k-1]+x[k])/2
    mn,mo = mass(G.mzn),mass(G.mzo)
    flux(i) = (G.dmdt[i]+G.dmdt[i+1])/2
    v = s[k]
    donor(i) = flux(i)*(s[flux(i)>=0 ? i : i+1]-v)^2
    storage = (mn*(w[k]-v)^2-mo*(old[k]-v)^2)/dt
    continuity = (mn-mo)/dt + (flux(k)-flux(k-1))
    local_rate = t.tdc_local(v,B.a[k],B.U[k],B.sup[k],B.ell[k],p)
    work = (pt[k-1]*G.dVdt[k-1]+pt[k]*G.dVdt[k])/2
    (2v*mass(m)*local_rate, 2v*mass(m)*F[k]/dt, v^2*continuity,
     storage, donor(k), -donor(k-1), work)
end

function exercise(n,theta,x)
    p = t.TDCPar(α_t=0.3)
    dt = 0.125
    r = collect(0.:n)
    # The historical speed can be negative at the BDF stage.
    old = [j in (1,n+1) ? 0. : (-1.)^j*j/8 for j in 1:n+1]
    w = [j in (1,n+1) ? zero(x) : x*(j%3)/4 for j in 1:n+1]
    s = theta*w+(1-theta)*old
    u = [(-1.)^j*(j+1)/2 for j in 1:n+1]
    G = t.TDCGeom(n,r,1 .+ r[1:n].^2,fill(2x,n),ones(n),u,diff(u))
    B = t.TDCBack(fill(3.,n+1),fill(0.2,n+1),fill(0.1,n+1),ones(n+1),
                  fill(x,n),ones(n))
    m = theta*G.mzn+(1-theta)*G.mzo
    F = similar(w)
    t.tdc_F!(F,w,old,G,B,dt,p;wθ=s,dmθ=m)
    gas = similar(w,n)
    for pressure in (nothing, [x*i for i in 1:n]), cen in (0.,0.5)
        Q,parts = t.tdc_exchange(w,old,G,B,dt,p;cen,Ptc=pressure,wθ=s)
        @test t.tdc_gas_exchange!(gas,w,old,G,B,dt,p;cen,Ptc=pressure,wθ=s) === gas
        @test isequal(gas,t.tdc_gas_exchange(Q))
        pt = pressure===nothing ? parts.Pt : pressure
        @test parts.Pt == [t.tdc_pturb(s[i],s[i+1],B.rhoz[i],p) for i in 1:n]
        @test iszero(parts.Fd[1]) && iszero(parts.Fd[end])
        @test sum(gas) ≈ -sum(Q) atol=16eps()*sum(abs,Q)
        @test sum(Q) ≈ sum(parts.dedt)+sum(pt.*G.dVdt) atol=32eps()*(sum(abs,Q)+sum(abs,parts.dedt)+sum(abs,parts.pdv))
        if iszero(cen) && x isa Float64
            for k in 2:n
                terms = power_terms(k,w,old,s,G,B,p,dt,m,F,pt)
                # Cancellation between residual and acceleration is expected.
                @test abs(Q[k]-sum(terms)) <= 64eps()*sum(abs,terms)
            end
        end
    end
    sum(gas)
end

@testset "Turbulent power on staggered cells" begin
    @test t.tdc_gas_exchange([2.,4.]) == [-6.]
    @test t.tdc_gas_exchange([2.,4.,6.]) == [-4.,-8.]
    for n in (1,2,7,17), theta in (0.5,1.)
        exercise(n,theta,0.875)
        d = ForwardDiff.derivative(x->exercise(n,theta,x),0.875)
        @test isfinite(d)
    end
end
end
