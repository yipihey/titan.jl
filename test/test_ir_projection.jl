module ProjectedInfrared
using Test
include("../scripts/ir_front.jl")

@testset "Analytic references for a central source" begin
    for tau in (4.,16.)
        one,late = front_reference(tau,100.,1,1,32)
        # Compare direct ray integration and the analytic integral
        # along each chord. At 3R/4c every path has switched on.
        @test one ≈ reference_flux(tau,64;core=100.) rtol=1e-12
        @test late ≈ last(front_reference(tau,100.,4,3,32)) rtol=1e-12
        before = [front_reference(tau,100.,rate,rate÷4,32) for rate in (4,8,16)]
        @test all(iszero,last.(before))
        @test all(diff(first.(before)) .< 0)
    end
    # The transfer kernel for uniform forcing integrated over distance
    # gives the elapsed time. Its first distance moment equals t²/2
    # for the second-order time integrator. The analytic coefficients
    # use the solver's Float64 constants, checked to accumulated ulps.
    for steps in (1,4,8,16)
        c = tr_kernel(steps)
        @test C2*sum(c) ≈ steps rtol=32eps()
        @test C2^2*sum(k*c[k] for k in eachindex(c)) ≈ steps^2/2 rtol=32eps()
    end
end

@testset "Streaming shares one finite-volume energy flux" begin
    geo = Rays.geometry([0.,0.1,0.25,0.7,1.])
    grid = geo.disk
    bath = 3.0
    old = Rays.isotropic(grid,[0.2,0.1,0.5,0.9])
    χ = [3.,1.,0.5,0.2]
    emit = [2.,1.,0.2,0.]
    h = 0.4
    raw = Rays.isotropic(grid,zeros(4))
    Rays.advance!(raw,old,grid,χ,emit,h,0.)
    projected = deepcopy(raw)
    # An independent flux, changed at two interior faces.
    power = raw.power_c + [0.,0.001,-0.002,0.,0.]
    offset = Rays.split_streaming!(projected,grid,χ,h,power,bath)
    @test offset[1]<0 && offset[2]>0 && offset[3]<0 && iszero(offset[4])
    @test projected.power_c == power
    @test projected.energy ≈ raw.energy+offset
    recomputed = Rays.moments!(projected,grid)
    @test recomputed ≈ old.energy+projected.change
    # Independent checks in each shell. Closing only the volume sum
    # would allow arbitrary energy transfer between adjacent shells.
    for k in 1:4
        defect = Rays.balance(grid,projected,χ,emit,h,k,recomputed[k]-old.energy[k])
        @test abs(defect) <= 64eps()*grid.volume[k]*bath
        @test projected.energy[k] > -bath
    end
    @test Rays.factors!(zeros(4),geo,projected,bath) ≈ Rays.factors!(zeros(4),geo,raw,bath)
    @test (bath .+ projected.inward)./(bath .+ projected.outward) ≈
          (bath .+ raw.inward)./(bath .+ raw.outward)
    # Do not clip an invalid flux or partially update the history.
    bad = copy(power)
    bad[end] = 1000.
    invalid = deepcopy(raw)
    @test isnothing(Rays.split_streaming!(invalid,grid,χ,h,bad,bath))
    @test invalid.inward == raw.inward && invalid.outward == raw.outward
    @test invalid.power_c == raw.power_c && invalid.energy == raw.energy
    dark = Rays.isotropic(grid,fill(-bath,4))
    @test isnothing(Rays.split_streaming!(dark,grid,χ,h,power,bath))
end

@testset "Directional positivity at a bright core edge" begin
    # The additive split made some dark rays negative on these grids.
    for n in (8,16,32,64), tau in (4.,16.), tie in (0.,1.)
        row = sphere(n,tau;core=100.,tie_hi=tie)
        @test row.min_I >= 0
        @test row.gap <= 2n*eps()*100
        @test max(row.energy_row,row.flux_row)<1e-10
    end
end

@testset "Implicit sphere, resolved transfer and diffusion" begin
    # Demand at least first-order spatial convergence within a
    # single regime. Through the blend the error need not be monotone.
    for depth in (0.08,4.,512.)
        samples = [sphere(n,depth) for n in (16,32,64)]
        for r in samples
            # No cancellation against the prescribed incident bath in
            # the analytic excess solution. Check angular quadrature
            # to roundoff on the scale of the bath.
            @test r.quad <= 64eps()
            @test r.min_I > 0
            @test max(r.energy_row,r.flux_row) < 1e-10
            @test r.gap <= 2r.n*eps()
        end
        errors = abs.([s.rel for s in samples])
        @test all(errors[1:2] .> 2 .* errors[2:3])
    end
end
end
