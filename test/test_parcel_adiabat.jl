using Test, Titan

@testset "First law for a parcel with delayed excitation" begin
    # Unit gas pressure and density. One internal excitation x contributes
    # energy but no pressure, with (1+iω) dx = 0.5 dlnρ + 0.25 dlnT.
    # The second species is inert. Only the background radiation is in LTE.
    for (T,rad) in ((1.,false),(1e4,true),(1e7,true))
        d = (;ρ=1.,T,p=1.,u=1.5,dp=[1.,1/T,0.,0.],du=[0.,1.5/T,1.,0.],
             dS=[0.5 0.25/T -1. 0.; 0. 0. 0. -2.])
        pr = rad ? Titan.Constants.A_RAD*T^4/3 : 0.
        for ω in (0.,1.,1e4,nothing)
            th = Titan.LinearResponse.lresp(d,ω;include_rad=rad)
            response = isnothing(ω) ? 0im : 1/(1+im*ω)
            # For a unit logarithmic density perturbation solve the energy
            # equation directly, then evaluate the pressure perturbation.
            q = 1 + 4pr - 0.5response
            cvT = 1.5 + 12pr + 0.25response
            dlnT = q/cvT
            dlnP = (1 + (1+4pr)*dlnT)/(1+pr)
            # At fixed pressure dlnρ = -(1+4pr)dlnT.
            cp = (cvT + (1+4pr)*q)/T
            # Well-conditioned inputs. Allow rounding in the complex
            # arithmetic and the products that convert log derivatives.
            @test th.gam1 ≈ real(dlnP) rtol=32eps()
            @test th.nad ≈ real(dlnT/dlnP) rtol=32eps()
            @test th.cp ≈ real(cp) rtol=32eps()
        end
    end
end
