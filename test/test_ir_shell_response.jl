using Test
include("../scripts/ir_shell_response.jl")

# The disk with one impact annulus has a single mean chord of length
# 4R/3. Integrate a constant source along the whole chord and average.
# Evaluate in high precision to avoid subtracting adjacent values in
# the transparent and diffusive limits.
function chord_response(R,h,chi,sigma)
    a = BigFloat(chi)+1/BigFloat(h)
    d = a*(4BigFloat(R)/3)
    B = (1+expm1(-d)/d)/a
    slope = ((1-(1+d)*exp(-d))/d-B*a)/a^2
    response = 1/(1-B*sigma)
    (;B,slope,response)
end

@testset "Shell response to a constant source and a changing opacity" begin
    for chi in (0.,1e-15,0.5,1.,1e5), fraction in (0.,0.75,1.), h in (0.01,1.,1e12)
        sigma = chi*fraction
        k = ir_kernel([0.,1.],[chi],[sigma],h)
        ref = chord_response(1.,h,chi,sigma)
        t = ir_thermal_response(k,1)
        # Use absolute errors relative to the separate source and
        # extinction contributions. Near pure scattering the inverse
        # scattering denominator amplifies rounding by ref.response.
        err = 64eps()*Float64(ref.response)
        @test t.direct ≈ ref.B*(chi-sigma) rtol=64eps()
        @test t.energy ≈ t.direct*ref.response rtol=err
        @test t.pressure ≈ t.energy/3 rtol=64eps()
        @test abs(t.defect) <= 64eps()
        @test abs(t.balance) <= err
        # Nonzero history on both halves. Include absorption of the
        # background ray, which would be missed by perturbing q alone.
        u = ir_material_response(k,[0.25 0.25 0. 0.],[0.125],[chi/4],[0.5],1)
        j = ref.B/2
        absorption = ref.slope*(0.125+big"0.25"/h)*chi/4
        @test abs(u.direct-j-absorption) <= 64eps()*(abs(j)+abs(absorption))
        @test u.energy ≈ (j+absorption)*ref.response rtol=err
        @test u.pressure ≈ u.energy/3 rtol=err
    end
end

@testset "Reversible spherical response and shell conservation" begin
    r = [0.,0.03,0.1,0.4,0.99,1.]
    chi = [100.,0.7,0.,1e-8,2.]
    scatter = [95.,0.2,0.,2e-9,1.5]
    k = ir_kernel(r,chi,scatter,10.)
    g = k.grid.disk
    # Reversing the order on a chord leaves the two cell factors
    # and the intervening transmission unchanged.
    for i in eachindex(chi),j in eachindex(chi)
        @test g.volume[i]*k.B[i,j] ≈ g.volume[j]*k.B[j,i] rtol=64eps()
    end
    for j in eachindex(chi)
        v = ir_thermal_response(k,j)
        energy = copy(k.out.energy)
        @test 0 <= v.pressure <= v.energy <= 1
        @test abs(v.balance)<=64eps()
        @test abs(v.defect)<=64eps()
        q = scatter .* energy
        q[j] += chi[j]-scatter[j]
        for i in eachindex(chi)
            gap = Rays.balance(g,k.out,chi,q,k.h,i)
            scale = g.volume[i]*(abs(energy[i])+k.h*(chi[i]*abs(energy[i])+abs(q[i])))+
                k.h*(abs(k.out.power_c[i])+abs(k.out.power_c[i+1]))
            @test abs(gap) <= 64eps()*scale
        end
    end
end
