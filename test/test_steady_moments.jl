module SteadyMoments
using Titan, Test
using Titan.BezierVEF: bezier_eddfac!
include("../scripts/steady_moments.jl")

@testset "Static moment solution with fixed angular factors" begin
    for r in ([0.,1.],[0.,1e-7,2e-7,.2,.4,1.]), s in (-1e-9,0.,0.1)
        # No pressure gradient or drag. Integrating a constant volume
        # source on the unit sphere gives y = (s - kx)r/3 and y(1)=x/2.
        n = length(r)-1
        k = .05
        u = steady_moments(r,fill(1/3,n),.5,zeros(n-1),fill(s,n),fill(k,n))
        ref = s/(1.5+k)
        @test u.x ≈ fill(ref,n) rtol=32eps()
        @test u.y ≈ r.*(ref/2) rtol=32eps()
        @test abs(u.residual)<=32eps()*abs(ref)
    end
    # Compare to the untransformed pressure equation with variable
    # angular factor, nonzero surface anisotropy and drag.
    r = [0.,0.1,0.4,1.]
    f,drag = [.333,.34,.4],[.003,.006]
    u = steady_moments(r,f,.55,drag,fill(.05,3),fill(.02,3))
    for k in 1:2
        q = vefq(f[k],f[k+1],r[k],r[k+1],r[k+2],true)
        @test abs(f[k+1]*(1+u.x[k+1])*q-f[k]*(1+u.x[k])/q+drag[k]*u.y[k+1])<8eps()
    end
    @test u.y[end] ≈ _outer_flux_over_c(.55,1+u.x[end],1.) atol=8eps()
end

@testset "Uniform emitter in an incident bath" begin
    # As optical depth tends to zero, the central excess in a unit
    # sphere is the emissivity times one radius. Refine the pressure
    # and flux equations together with the tangent-ray mesh.
    errors = Float64[]
    for n in (8,16,32,64,128,256)
        r = collect(0:n)./n
        f,h = zeros(n),zeros(n+1)
        tau = 1e-6
        g = bezier_eddfac!(f,h,r,fill(tau,n),fill(2.,n);I_out=1.).g_out
        volumes = zone_volume.(r[1:n],r[2:end],true)
        drag = [tau*(volumes[k]+volumes[k+1])/(2face_area(r[k+1],true)) for k in 1:n-1]
        u = steady_moments(r,f,g,drag,fill(tau,n),fill(tau,n))
        push!(errors,abs(u.x[1]/(-expm1(-tau))-1))
        @test abs(u.residual)<=32eps()*tau
    end
    @info "Uniform emitting sphere" errors=Tuple(errors)
    @test all(diff(errors).<0)
end
end
