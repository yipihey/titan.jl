using Test
include("../scripts/cloud_thermal.jl")

@testset "Two thermal reservoirs with linear exchange" begin
    # Gas energies E₁ = 4T₁, E₂ = 8T₂. With area 2, the face power
    # 2K(T₁-T₂) has eigenvalues 0 and -3K/4. Both reservoirs also
    # lose energy at a common fractional rate 1/8.
    T = [8.,4.]
    for K in (2.,-2.,0.), h in (2.0^-12,2.0^-13)
        function sample(k,t)
            x = copy(T)
            x[k] = t
            dm = [2.,8.]
            e = [2x[1],x[2]]
            drive = 4*(x[1]-x[2])
            loss = (4-K)*(x[1]-x[2])
            flux = drive-loss
            conv = [-2flux,2flux]
            power = conv - e .* dm ./ 8
            (;power,conv,e,dm,drive,loss,flux)
        end
        a = thermal_columns(sample,T,2.,h)
        @test (a.capacity_1,a.capacity_2) == (4.,8.)
        @test (a.inner,a.outer) == (-K/2,-K/4)
        @test a.drive_rate == -3
        @test a.loss_rate == 3*(4-K)/4
        @test a.pair_rate == -3K/4
        # LAPACK eigensolver rounds even the zero eigenvalue of
        # the conservative pair to O(eps) times the matrix scale.
        @test a.conv_rate ≈ max(0.,-3K/4) atol=8eps()
        @test a.gas_rate ≈ max(0.,-3K/4)-1/8 atol=8eps()
        @test a.other_rate == -1/8
    end
    @test_throws ErrorException thermal_columns(nothing,[1.],2.,1/8)
    @test_throws ErrorException thermal_columns(nothing,T,2.,0.)
    @test_throws ErrorException thermal_columns(nothing,T,0.,1/8)
    constant(k,t) = (;dm=ones(2),e=ones(2))
    @test_throws ErrorException thermal_columns(constant,T,2.,1/8)
end
