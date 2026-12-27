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

        # Also exercise the 4-column batched upper-band solver (_lus_mat_4cols!)
        D5, L15, L25, U15, U25 = ntuple(_ -> zeros(5,5,3), 5)
        for k in 1:3, i in 1:5
            D5[i,i,k] = 1.0
        end
        D5[3,3,1] = d
        for c in 1:5
            U15[3,c,1] = c * d
            U25[3,c,1] = -c * d
        end
        mn5 = Titan.BlockSolver._elim_penta_blocks!(D5,L15,L25,U15,U25,
            zeros(Int,5,3),zeros(5),3,5,Inf)
        @test mn5 == abs(d)
        @test U15[3,:,1] == [1.0, 2.0, 3.0, 4.0, 5.0]
        @test U25[3,:,1] == [-1.0, -2.0, -3.0, -4.0, -5.0]
    end
end
