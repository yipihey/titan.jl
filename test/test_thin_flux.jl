# Independent angular integral for a constant-source spherical cloud
# illuminated by a uniform isotropic background, at half the radius.
using Test, Titan, ForwardDiff
using Titan.BezierVEF: bezier_eddfac!
using Titan.Residuals: _thin_flux_over_c

function sphere_reference(r,τ,S,bg,bins)
    # Integrate over paired directions using two Gauss nodes per
    # interval and pairwise sums. Remove the background analytically.
    # This resolves changes smaller than the midpoint rule error.
    function ray(i)
        μ = (i-0.5+(isodd(i) ? 1 : -1)*(0.5-1/sqrt(3)))/bins
        x = r*μ
        half = sqrt(1-r^2+x^2)
        near,far = -expm1(-τ*(half-x)),-expm1(-τ*(half+x))
        ((near+far)/2,μ*(far-near)/2)
    end
    iseven(bins) || error("Need two samples per interval")
    samples = ray.(1:bins)
    bg+(S-bg)*sum(first,samples)/bins,(S-bg)*sum(last,samples)/bins
end

@testset "Total radiation energy in the thin flux row" begin
    # h is held fixed for the local linearization. No flux or artificial
    # diffusion is allowed through a face where the formal moment H vanishes.
    for h in (-0.2,-1e-14,0.0,1e-14,0.2)
        f(x) = _thin_flux_over_c(h,x[1],x[2])
        x = [1.25,0.75]
        @test f(x) == h * (h < 0 ? last(x) : first(x))
        @test ForwardDiff.gradient(f,x) == [max(h,0),min(h,0)]
    end
    for S in (0.5,2.0)
        J,H = sphere_reference(0.5,0.01,S,1.0,65536)
        # The change on angular refinement of the independent integral
        # should be negligible compared with the tangent-ray mesh error.
        _,coarse = sphere_reference(0.5,0.01,S,1.0,32768)
        errors = Float64[]
        for n in (32,64,128,256)
            h = zeros(n+1)
            bezier_eddfac!(zeros(n),h,collect(0:n)./n,fill(0.01,n),fill(S,n);I_out=1.0)
            ratio = h[n÷2+1]
            flux = _thin_flux_over_c(ratio,J,J)
            @test sign(flux) == sign(S-1)
            push!(errors,abs(flux/H-1))
        end
        @test abs(coarse/H-1) < last(errors)^2
        @test all(diff(errors) .< 0)
        # Demand better than 0.1% on this smooth angular field. The
        # independent integral uses no Titan quadrature or opacity routine.
        @test last(errors) < 1e-3
        @info "Incident bath sphere" S J H errors
    end
end

include("../scripts/background_balance.jl")
@testset "Thin energy flux in the assembled residual" begin
    # Trial F=0 isolates the forcing requested by the assembled interior row.
    # Give both adjacent cells the independently integrated mean intensity.
    n = 128
    j = n÷2+1
    for S in (0.5,2.0)
        J,H = sphere_reference(0.5,0.01,S,1.0,65536)
        (;R,L,st,E) = radiation_rows(n,0.01,0.0,false;source_ratio=S,energy_ratio=J)
        computed_H = -R[(j-1)*L.neqn+idx_F(L,1)]/(4π*st.r[j]^2*E)
        @test sign(computed_H) == sign(H)
        # Keep the assembled-row allowance independent of improvements
        # in the tangent-ray quadrature above.
        @test computed_H ≈ H rtol=0.002
    end
end

using Titan.Residuals: _outer_flux_over_c

@testset "Incident and outgoing hemispheres at the surface" begin
    # For uniform incident light the mean inward direction cosine is 1/2,
    # even if the outgoing intensity is strongly anisotropic.
    @test _outer_flux_over_c(0.5,1.,1.) == 0
    @test _outer_flux_over_c(0.75,2.,0.) == 1.5
    @test _outer_flux_over_c(0.75,0.5,1.) == -0.25
    @test _outer_flux_over_c(0.75,1.,1.) == 0.125
    @test ForwardDiff.gradient(x->_outer_flux_over_c(x...),[0.75,2.,1.]) == [1.5,0.75,-0.625]
    # Supply the exact surface mean so a cell-centre extrapolation error
    # cannot mask a wrong hemispherical closure. Probe both flux directions.
    for τ in (0.01,0.5), S in (0.5,2.0)
        J,H = sphere_reference(1.,τ,S,1.,65536)
        errors = Float64[]
        for n in (32,64,128,256)
            h = zeros(n+1)
            g = bezier_eddfac!(zeros(n),h,collect(0:n)./n,fill(τ,n),fill(S,n);I_out=1.).g_out
            flux = _outer_flux_over_c(g,J,1.)
            push!(errors,abs(flux/H-1))
            if n==256
                @info "Surface flux" τ S H flux previous=g*(J-1) errors
            end
        end
        @test all(diff(errors) .< 0)
        @test last(errors) < 1e-3  # same angular accuracy as the interior test
        n = 128
        (;R,L,E) = radiation_rows(n,τ,0.,false;source_ratio=S,energy_ratio=J)
        target = -R[n*L.neqn+idx_F(L,1)]/(C_LIGHT*E)
        @test target ≈ H rtol=0.002
    end
end
