# The apparent temperature of a lab-isotropic Planck bath in a frame
# moving at beta*c is T*sqrt(1-beta^2)/(1+beta*mu). Integrate intensities
# in the moving frame without calling the derivative-weight routine.
using Test
include("../scripts/background_groups.jl")

function angular_flux(beta,T,edges,N)
    w = zeros(length(edges)+1)
    b = similar(w)
    for i in 1:N
        μ = (2i-1)/N-1
        ratio = sqrt(1-beta^2)/(1+beta*μ)
        planck_group_fracs!(b,T*ratio,length(b),edges)
        w .+= μ*ratio^4 .* b
    end
    w ./= -N*(4/3)*beta
end

@testset "First-order incident dipole and band-edge transport" begin
    for edges in (Float64[], RadiationConfig().edges_ev, [0.002,0.01,0.02,0.03,0.05])
        weights = planck_dB_group_fracs!(zeros(length(edges)+1),54.5,length(edges)+1,edges)
        for beta in (-1e-5,1e-5)
            a = angular_flux(beta,54.5,edges,1024)
            b = angular_flux(beta,54.5,edges,2048)
            extrapolated = (4b-a)/3
            # O(beta²) finite-speed correction after normalization by beta.
            # A numerical derivative loses O(eps/beta) to cancellation.
            err = maximum(abs,extrapolated.-weights)
            @info "Angular integral" edges beta err
            @test err < 10*(beta^2+eps()/abs(beta))
        end
        q = groups(edges)
        # At tau=1e-8 the first-order radiation drag work left in the
        # energy sum scales as tau*|v|/c. Test each frequency bin.
        @test maximum(abs,q.energies) < 1e-8*1e5/C_LIGHT + 32eps()
        @test maximum(abs,q.fluxes) < 32eps()
        @test maximum(abs,q.outer) < 32eps()
    end
end
