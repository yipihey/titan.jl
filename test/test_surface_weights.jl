module SurfaceWeightChecks
using Test, Titan
using Titan.Constants: M_SUN
using Titan.Trbdf2: error_peak
include("audit_collar.jl")

@testset "Partial ionization and the zero-flux limit under shell subdivision" begin
    for n in (1,2,4)
        for speed in (-1e8,0.)
            p = collar(n,speed)
            @test p.weight == 1 && p.value > 1
        end
        stagnant = halo(n,0.)
        @test stagnant.value == halo(n,1e-18).value
        @test stagnant.weight == 1
        @test halo(n,100.).value ≈ halo(1,100.).value
    end
end

@testset "Surface mass weighting retains fast inflow" begin
    s,cfg,_ = Titan.ABN02.production(:eulerian;nz=12)
    # A hot interior with column > 8 and a neutral shell just outside.
    # Only error_peak uses this manufactured state. No hydro step is taken.
    s.u .= 0
    s.T .= 5000.0
    s.T[1:3] .= 12000.0
    s.r .= (0:s.nz) .* 1e13
    s.rho .= 1e-11
    s.rho[1:3] .= 1e-7
    s.x_chem[1,4] = 0.001
    s.m[1] = 0.
    function peak(column,mid_speed,end_speed,face)
        s.rho[4] = column/(s.r[5]-s.r[4])
        for k in 1:s.nz
            s.m[k+1] = s.m[k]+4π/3*(s.r[k+1]^3-s.r[k]^3)*s.rho[k]
        end
        @test s.m[4] > 2M_SUN
        initial,mid,final=copy(s),copy(s),copy(s)
        mid.u[face]=mid_speed
        final.u[face]=end_speed
        # Keep the face velocity curvature zero. Isolate the density row.
        initial.u[face]=mid_speed-(end_speed-mid_speed)*Titan.Trbdf2.GAMMA/(1-Titan.Trbdf2.GAMMA)
        mid.rho[4]*=1.01
        p=error_peak(initial,mid,final,cfg)
        @test (p.k,p.family)==(4,:rho)
        p.weight
    end
    for column in (1.0,1e-3)
        @test 0 < peak(column,0.,0.,4) < 1
        for face in (4,5)
            @test peak(column,-1e8,0.,face)==1.
            @test peak(column,0.,1e8,face)==1.
        end
    end
end
end
