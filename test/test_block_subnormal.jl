using Titan, Test

@testset "Finite block ratios for subnormal pivots" begin
    # Exercise elimination after scaling. A tiny pivot can still have an
    # exactly representable ratio with each of the two upper bands.
    for d in (2.0^-1030, -2.0^-1030, 2.0^-1022, 1.0)
        D, L1, L2, U1, U2 = ntuple(_ -> zeros(2,2,3), 5)
        for k in 1:3
            D[1,1,k] = D[2,2,k] = 1.0
        end
        D[2,2,1] = d
        U1[2,1,1] = d
        U2[2,2,1] = -2d
        mn = Titan.BlockSolver._elim_penta_blocks!(D,L1,L2,U1,U2,
            zeros(Int,2,3),zeros(2),3,2,Inf)
        @test mn == abs(d)
        @test U1[:,:,1] == [0.0 0.0; 1.0 0.0]
        @test U2[:,:,1] == [0.0 0.0; 0.0 -2.0]
    end
end
