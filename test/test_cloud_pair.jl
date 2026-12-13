using Test
include("../scripts/cloud_pair.jl")

@testset "Heat exchange with a pressure constraint" begin
    # Ideal gas with R=1, cv=2, cp=3, unequal masses and equal pressure.
    # A heat exchange at constant pressure changes each temperature by
    # ±1/(3m) per unit heat and transfers volume 1/3 to the inner shell.
    for h in (2.0^-12,2.0^-13,2.0^-14), slope in (-2.,0.,1.)
        function sample(j,x)
            T = [2.,1.]
            j<=2 && (T[j] *= 1+x)
            v = j==3 ? 2x : 0.
            vol = [2+v,4-v]
            dm = [1.,4.]
            p = dm .* T ./ vol
            drive,loss = 4(T[1]-T[2]),T[1]-T[2]
            (;dm,vol,p,e=2T,drive,loss,flux=drive-loss,area=2(1+slope*v))
        end
        base = sample(1,0.)
        r = pair_response(sample,base,h)
        @test r.fixed_rate == -3.75
        # The volume derivative of P ∝ 1/V has relative truncation
        # h²/(1-h²) in the smaller cell. Allow for this in the 3-row
        # solve and the sum of the two luminosity derivatives.
        @test r.T1_fraction ≈ 1/3 atol=h^2
        @test r.T2_fraction ≈ -1/6 atol=h^2
        @test r.dV_fraction ≈ 1/3 atol=h^2
        @test r.area_rate ≈ -2slope atol=4h^2
        @test r.rate ≈ -2.5-2slope atol=8h^2
        @test r.rate ≈ r.drive_rate+r.loss_rate+r.area_rate
        @test r.closure <= 4eps()
    end
    @test_throws ErrorException pair_response(nothing,nothing,0.)
    @test_throws ErrorException verify_cloud_inputs("","",[2,1])
    @test_throws ErrorException verify_cloud_inputs("","",[1,1])
    @test_throws ErrorException verify_cloud_inputs("","",2,1)
end
