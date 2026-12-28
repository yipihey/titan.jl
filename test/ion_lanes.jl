module IonLaneChecks
using Test, ForwardDiff, Titan
import Titan.FreeEnergyEOS as EOS

function moments(seeds)
    T = ForwardDiff.Dual{Nothing}(3.2e4,seeds...)
    scalar(x) = oftype(T,x)
    rho = scalar(1e-6)
    H = 0.7rho / Titan.Constants.M_H
    He = 0.286rho / (4Titan.Constants.M_H)
    gas = EOS.metal_comp_from_z(rho,0.014)
    hi = EOS.metal_ions_fixed_hhe(rho,T,zero(T),0.2H,0.8H,0.1He,0.7He,0.2He,
                                 scalar(1.5e16),gas;mode=:exact)
    (hi.n_I,hi.n_I_ion,hi.ne_I,hi.S53_I,hi.v_ub_I,hi.f_id_I,hi.e_ion_I)
end

@testset "Sparse ion derivatives clear previously active lanes" begin
    reference = moments((1.,))
    @test !iszero(ForwardDiff.partials(reference[3])[1])
    for width in (2,8,16)
        # Reuse the same scratch matrix with changing masks and dual widths.
        for active in (1:width, width:width, 1:1, 1:0)
            result = moments(ntuple(i -> Float64(i in active),width))
            for (observed,single) in zip(result,reference)
                @test ForwardDiff.value(observed) == ForwardDiff.value(single)
                expected = ForwardDiff.partials(single)[1]
                for i in 1:width
                    @test ForwardDiff.partials(observed)[i] == (i in active ? expected : 0.)
                end
            end
        end
    end
end
end
