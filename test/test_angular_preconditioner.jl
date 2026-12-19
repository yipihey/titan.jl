using Test, LinearAlgebra, Titan
using Titan.Config: TitanConfig, RadiationConfig
using Titan.Residuals: EqLayout, idx_E, idx_F

# Keep top-level test scope and dynamic module lookup outside the measurement.
angular_allocations(z, nk, angular) =
    @allocated Titan.NewtonKrylov._correct_angular!(z, nk, nk.δ, angular)

@testset "Angular correction to the right band preconditioner" begin
    NK = Titan.NewtonKrylov
    BS = Titan.BlockSolver
    L = EqLayout(TitanConfig(radiation=RadiationConfig(enabled=true)))
    n, m = 5, L.neqn
    nk = NK.NKWorkspace(m, n + 1)
    fill!(nk.floor_mask, false)
    # Independently build the dense operator and its five block bands.
    # A passive column exercises the Schur back substitution, including
    # the effect of angular corrections on rows outside the chosen group.
    B = zeros(nk.n, nk.n)
    for k in 1:n+1, d in -2:2
        1 <= k+d <= n+1 || continue
        for i in 1:m, j in 1:m
            row, col = (k-1)*m+i, (k+d-1)*m+j
            entry = i != j && j == m ? 0.0 : sin(row+2col)/(4m)
            B[row,col] = nk.E[d+3][i,j,k] = (row==col ? 2.0 : 0.0) + entry
        end
    end
    @test BS.factorize!(nk.penta, nk.E)
    @test nk.penta.npass == 1
    D = [cos(i - 2j)/n for i in 1:2n+1, j in 1:n]
    for g in (1, 3, L.ng)
        energy = [(j-1)*m + idx_E(L,g) for j in 1:n]
        flux = [(j-1)*m + idx_F(L,g) for j in 1:n+1]
        rows = vcat(energy, flux)
        A = copy(B)
        A[rows,energy] .+= D
        response = NK.AngularResponse(g,D)
        angular = NK._angular_factor(nk,L,response)
        @test !isnothing(angular)
        for b in (sin.(1:nk.n), cos.(1:nk.n))
            z = BS.solve!(similar(b),nk.penta,b)
            NK._correct_angular!(z,nk,nk.δ,angular)
            # Allow one rounding unit per summand of a dense residual.
            @test norm(A*z-b,Inf) <= nk.n*eps()*(opnorm(A,Inf)*norm(z,Inf)+norm(b,Inf))
            @test z ≈ A\b rtol=nk.n*eps()
            @test angular_allocations(z,nk,angular) == 0
        end
        for constrained in (first(energy), last(flux))
            nk.floor_mask[constrained]=true
            @test isnothing(NK._angular_factor(nk,L,response))
            nk.floor_mask[constrained]=false
        end
    end
    @test_throws ArgumentError NK._angular_factor(nk,L,NK.AngularResponse(0,D))
    @test_throws DimensionMismatch NK._angular_factor(nk,L,NK.AngularResponse(3,D[2:end,:]))
    @test isnothing(NK._angular_factor(nk,L,NK.AngularResponse(3,fill(NaN,size(D)))))

    # With B = I and D = -I on the energy rows the reduced system is
    # exactly singular. The original band factors must remain usable.
    for block in nk.E
        fill!(block, 0.0)
    end
    for k in 1:n+1, i in 1:m
        nk.E[3][i,i,k] = 1.0
    end
    @test BS.factorize!(nk.penta, nk.E)
    singular = vcat(-Matrix{Float64}(I,n,n),zeros(n+1,n))
    @test isnothing(NK._angular_factor(nk,L,NK.AngularResponse(3,singular)))
    b = cos.(1:nk.n)
    @test BS.solve!(similar(b),nk.penta,b) == b
end
