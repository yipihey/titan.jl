module GasIncrementTests

using Titan, Test, ForwardDiff
using Titan.Residuals: GasStorage, _mass_storage, _internal_storage, build_old_stage
using Titan.Trbdf2: _cb, B_BDF, combine_bdf2_old

# Products of three Float64 inputs fit exactly in 256 bits. Compute a
# separate reference without rounding any intermediate shell quantities.
function exact(p)
    rho,V,e = BigFloat.(p)
    (rho*V,rho*V*e)
end
increments(p,old) = (_mass_storage(p[1],p[2],old),_internal_storage(p...,old))

function check_increment(p,old,ref)
    observed = increments(p,old)
    current = exact(p)
    for j in 1:2
        delta = current[j]-ref[j]
        scale = abs(current[j])+abs(ref[j])
        # One final rounding plus a second-order allowance for the two
        # products, extrapolation and difference in two-part arithmetic.
        budget = eps()*abs(delta) + 8eps()^2*scale
        @test abs(BigFloat(observed[j])-delta) <= budget
    end
end

@testset "Mass and gas energy products in TR and BDF" begin
    setprecision(BigFloat,256) do
        for e in (-9.675456611065799e12, 1.234e14, 0.)
            rho,V = 1.704e-25,5.17e61
            a = (rho,V,e)
            g = (nextfloat(rho),V,prevfloat(e))
            old = GasStorage(a...)
            mid = _cb(GasStorage(g...),old)
            @test increments(a,old)==(0.,0.)
            ref = exact(g) .+ BigFloat(B_BDF).*(exact(g).-exact(a))
            for p in (g,a,(prevfloat(rho),nextfloat(V),nextfloat(e)),
                      (rho*0.7,V*1.1,e*1.2))
                check_increment(p,old,exact(a))
                check_increment(p,mid,ref)
            end
            # The differentiated storage must retain radius variations
            # through V even for a constrained Eulerian grid.
            x = collect(g)
            F(y) = collect(increments(y,mid))
            d = ForwardDiff.Dual.(x,1.)
            @test ForwardDiff.value.(F(d)) == F(x)
            r,v,u = x
            @test ForwardDiff.jacobian(F,x) == [v r 0.; v*u r*u r*v]
        end
        # Adjacent specific energies with identical rounded products.
        e = nextfloat(1.5,2)
        @test 1.5*e == 1.5*nextfloat(e)
        @test _internal_storage(1.,1.5,nextfloat(e),GasStorage(1.,1.5,e)) == 1.5*eps(e)
        @test _mass_storage(nextfloat(e),1.5,GasStorage(e,1.5,1.)) == 1.5*eps(e)
    end
end

@testset "Reconstruct histories from the actual old and TR states" begin
    cfg = TitanConfig(radiation=RadiationConfig(enabled=false),
        microphysics=MicrophysicsConfig(eos=:ideal,kinetics=:none,
            include_deuterium=false,include_nucnet=false,include_neutrinos=false),
        convection=ConvectionConfig(enabled=false))
    a = SimState(5,cfg)
    a.r .= (0:5).*1.0e19
    a.rho .= 1.8e-25
    a.T .= 873.24
    g = copy(a)
    g.rho .= nextfloat.(a.rho)
    g.T .= prevfloat.(a.T)
    g.r[3] = nextfloat(a.r[3])
    old = build_old_stage(a,cfg)
    tr = build_old_stage(g,cfg)
    mid = combine_bdf2_old(a,g,cfg;old_n=old)
    @test mid.gas == combine_bdf2_old(a,g,cfg).gas
    for k in 1:a.nz
        p = (a.rho[k],old.dV[k],old.e_int[k])
        q = (g.rho[k],tr.dV[k],tr.e_int[k])
        check_increment(q,old.gas[k],exact(p))
        check_increment(q,mid.gas[k],exact(q).+BigFloat(B_BDF).*(exact(q).-exact(p)))
    end
end

end
