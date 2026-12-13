using Test
include("../scripts/cloud_ray_pulse.jl")

@testset "Impact annuli partition a fixed sphere" begin
    for r in ([0.,1.], [0.,1.,1+2.0^-32,2.], [0.;10.0.^range(9,20,length=200)])
        g = Rays.disk(r)
        n = length(r)-1
        volume = zeros(n)
        idx = 0
        for j in 1:n, k in j:n
            idx += 1
            volume[k] += 2*g.area[j]*g.length[idx]
        end
        # Summing k positive volume contributions per shell.
        for k in 1:n
            @test isapprox(volume[k],g.volume[k];rtol=(16+k)*eps())
        end
        @test sum(g.area) ≈ π*r[end]^2
        a = Rays.isotropic(g,ones(n))
        b = Rays.isotropic(g,zeros(n))
        χ = inv.(diff(r))
        Rays.advance!(b,a,g,χ,χ,r[end],1.)
        @test maximum(abs,b.energy.-1) <= (16+n)*eps()
        @test iszero(b.power_c[1])
        @test_throws ArgumentError Rays.advance!(a,a,g,χ,χ,r[end],1.)
    end
    @test_throws ArgumentError Rays.disk([0.,1.,1.])
    @test_throws ArgumentError Rays.disk([1.,2.])
end

@testset "Storage and transport use the same attenuation" begin
    for d in (1e-24,1e-16,1e-9,0.125,prevfloat(0.5),0.5,3.,1e6), I in (0.,1.), S in (0.,1.)
        out,m = Rays.segment(I,S,d)
        # Evaluate even tiny departures from a zero incident intensity.
        t = BigFloat(d)
        exact = I*exp(-t)-S*expm1(-t)
        mean = S-(I-S)*expm1(-t)/t
        @test isapprox(out,Float64(exact);rtol=8eps())
        @test isapprox(m,Float64(mean);rtol=8eps())
    end
    g = Rays.disk([0.,1.,3.,4.])
    a = Rays.isotropic(g,[1.,0.,2.])
    b = Rays.isotropic(g,zeros(3))
    χ,j = [0.,1.,3.],[1.,4.,0.]
    Rays.advance!(b,a,g,χ,j,0.75,0.1)
    @test all(>=(0),b.energy)
    for k in 1:3
        @test abs(Rays.balance(g,b,χ,j,0.75,k))/g.volume[k] <= 64eps()
    end
end

@testset "Net flux survives cancellation of the two beams" begin
    g = Rays.disk([0.,1.])
    old = Rays.isotropic(g,[1.])
    out = deepcopy(old)
    direct = zeros(2)
    for d in (1e-25,1e-18,1e-12,0.1,0.5,2.,800.), S in (0.,0.75,1.,2.)
        # Two equal segments with constant effective source and incident
        # intensity 1. Set old=S to include the time term without a source jump.
        old.inward[1] = old.outward[1] = old.energy[1] = S
        Rays.advance!(out,old,g,[0.],[0.],g.length[1]/d,1.;direct_c=direct)
        exact = g.area[1]*(S-1)*(-expm1(-2d))
        @test out.power_c[2] ≈ exact rtol=12eps()
        if d<=1e-18 && S!=1
            @test direct[2]==0 && out.power_c[2]!=0
        end
    end
    # Directional history breaks the equality of the two sources.
    for d in (1e-23,1e-4,0.5,2.,80.)
        ex = exp(-d)
        result = Rays.paired_difference(0.2,1.,0.75,1.5,ex,-expm1(-d))
        t = exp(-BigFloat(d))
        ref = ((t+(1-t)*0.75)+BigFloat(0.2))*t + (1-t)*1.5 - 1
        @test result ≈ Float64(ref) rtol=8eps()
    end
end

@testset "Compact pulse crosses the core and escapes" begin
    @test exact_mean(0.,0.25,0.) == pulse(0.25)
    @test exact_mean(0.,0.5,0.) == 0.
    @test exact_mean(0.5,0.5,0.) ≈ 1/12
    previous = fill(Inf,4)
    for n in (16,32,64,128)
        steps = 4n
        rows = ray_pulse(n,steps,1e-7)
        for (i,s) in enumerate(rows)
            @test s.min_excess >= 0.
            @test abs(s.relative_gap) <= 8steps*eps()
            @test s.worst_shell <= 16n*eps()
            @test s.volume_l1 < previous[i]
            previous[i] = s.volume_l1
        end
        @test last(rows).first < rows[2].first < first(rows).first
    end
end

@testset "Radial stress and projected area" begin
    r = [0.,1.,1.1,1.2,1e10,1.1e10]
    g = Rays.disk(r)
    w = Rays.pressure_weights(r,5)
    state = Rays.isotropic(g,[1.,0.1,2.,3.,0.])
    for k in 1:5
        @test 2sum(w[k,:]) ≈ g.volume[k]/3 rtol=16eps()
        P = Rays.pressure_integral(g,state,w,k)/g.volume[k]
        @test P ≈ state.energy[k]/3 rtol=16eps()
    end
    # A narrow central pencil crossing a distant shell has μ² ≈ 1.
    @test w[5,1] ≈ g.area[1]*g.length[5] rtol=16eps()
end

@testset "Sub-ulp step changes accumulate in the angular history" begin
    grid = Rays.disk([0.,1.])
    old = Rays.isotropic(grid,[1.])
    out = deepcopy(old)
    h = eps()/16
    for i in 1:64
        Rays.advance!(out,old,grid,[0.],[1.],h,1.)
        @test out.change[1] ≈ h rtol=16eps()
        @test abs(Rays.balance(grid,out,[0.],[1.],h,1)) <= 16eps()*h*grid.volume[1]
        old,out = out,old
    end
    @test old.inward[1]==old.outward[1]==1+64h
end
