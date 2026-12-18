using Test
include("ir_exterior_front.jl")

@testset "stored, absorbed and transmitted illumination" begin
    # The only illuminated exterior segment has mean length
    # 2/3*(7-3sqrt(3)). Vacuum with initially zero contrast
    # gives exp(-L/h) out of the implicit trapezoidal solve. The BDF
    # history is 2(1+B) times the first formal mean in this case.
    length_cm=(7-3sqrt(3))*2/3
    @test length_cm>1.
    h=GAMMA/2
    tr=exp(-length_cm/h)
    m=(1-tr)*h/length_cm
    bdf=tr+2*(1+B_BDF)*m*(1-tr)
    for chi in (0.,1.), p in (1,8), n in (1,8)
        x=illumination([0.,1.,2.],[chi,chi],2,1/C_LIGHT,n,p)
        # One rounding allowance per stage per segment for the
        # accumulated inventory plus the final power summation.
        @test abs(x.mean[end]+x.loss-1)<=(2p*n+4)*eps()
        @test x.minimum_total>0.
        if iszero(chi) && p==n==1
            @test x.last[end]≈bdf rtol=8eps()
            @test x.mean[end]≈(1-C2)*tr+C2*bdf rtol=8eps()
        end
    end
end

@testset "arrival and inventory on a single outward chord" begin
    r=[0.,1.,2.]
    L=(7-3sqrt(3))*2/3
    for cap in (0,2), extinction in (0.,1.)
        for steps in (1,8)
            v=front(r,[0.,extinction],2,1/C_LIGHT,steps,cap)
            @test v.mean[end]==v.endpoint[end]==0.
            @test abs(v.inventory+v.absorbed-1)<=(steps+4)*eps()
            cap>0 && @test v.maxpieces<=cap
        end
        v=front(r,[0.,extinction],2,2/C_LIGHT,1,cap)
        @test v.endpoint[end]≈exp(-L*extinction) rtol=8eps()
        @test v.mean[end]≈(1-L/2)*v.endpoint[end] rtol=8eps()
    end
end
