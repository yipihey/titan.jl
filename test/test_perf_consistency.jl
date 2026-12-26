using Titan, Test, LinearAlgebra, ForwardDiff

@testset "Small partial pivoting and multiple RHS" begin
    D = Titan.DualIFT
    piv = zeros(LinearAlgebra.BlasInt, 3)
    A = [0.0 2 1; 3 1 4; 2 5 1]
    B = [2.0 4; 0 1; 5 6]
    F = copy(A)
    @test D._lu_small!(F, piv)
    X = view(hcat(B, B), :, 1:2)
    @test D._ldiv_small!(F, piv, X) ≈ A \ B
    rhs = hcat(B, B)
    D._ldiv_small_cols!(F, piv, rhs, UInt64(0b1001))
    @test rhs[:,[1,4]] ≈ A \ B
    @test rhs[:,2:3] == B[:,[2,1]]
    @test_throws DimensionMismatch D._ldiv_small_cols!(F, piv, rhs, UInt64(0b10000))
    @test !D._lu_small!(zeros(3,3), piv)
    @test_throws DimensionMismatch D._lu_small!(zeros(3,2), piv)
    @test_throws DimensionMismatch D._ldiv_small!(F, piv, zeros(2,1))
    d = 2.0^-1030
    F = [d 0.0; d/2 1.0]
    resize!(piv, 2)
    @test D._lu_small!(F, piv)
    @test F[2,1] == 0.5
    @test D._ldiv_small!(F, piv, reshape([d,1.0],2,1)) == ones(2,1)
end

@testset "Trace carbon density and its active derivative" begin
    R = Titan.Residuals
    (;cfg) = Titan.ABN02.production(:eulerian; nz=12)
    i = findfirst(==(6), R.NUC_ZZ)
    for z in (0.0, 1e-14, 4e-12, 1e-10)
        y = ForwardDiff.Dual(z/R.NUC_AA[i], 1.0)
        Y = fill(zero(y), R.NNUC_NS)
        Y[i] = y
        comp = Titan.FreeEnergyEOS._comp_from_nuc(1.0, Y, R.NUC_ZZ, R.NUC_AA)
        @test comp.has_metals == (z > 0)
        if z > 0
            @test only(comp.metals)[3] == Titan.Constants.N_AVOG * y
            @test R._ynuc_eos_lane_mask(Y,cfg) == 1
            @test R._ynuc_chem_lane_mask(Y,cfg) == 1
        end
    end
end
