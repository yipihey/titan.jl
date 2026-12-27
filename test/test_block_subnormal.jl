using Titan, Test

@testset "Finite block ratios for subnormal pivots" begin
    # Exercise elimination after scaling. A tiny pivot can still have an
    # exactly representable ratio with each of the two upper bands.
    # Five active columns require both the batched and scalar paths.
    for m in (2,5), d in (2.0^-1030, -2.0^-1030, 2.0^-1022, 1.0)
        D, L1, L2, U1, U2 = ntuple(_ -> zeros(m,m,3), 5)
        for k in 1:3, j in 1:m
            D[j,j,k] = 1.0
        end
        D[m,m,1] = d
        U1[m,:,1] .= d
        U2[m,:,1] .= -2d
        S = Titan.BlockSolver.PentaSolver(m,3)
        mn = Titan.BlockSolver._elim_penta_blocks!(D,L1,L2,U1,U2,
            S.piv,zeros(m),S.lu_llo,S.lu_lhi,S.lu_ulo,S.lu_uhi,S.lu_lpiv,
            zeros(Int,m),3,m,Inf)
        @test mn == abs(d)
        @test U1[:,:,1] == [i==m ? 1.0 : 0.0 for i in 1:m, j in 1:m]
        @test U2[:,:,1] == [i==m ? -2.0 : 0.0 for i in 1:m, j in 1:m]
    end
end
