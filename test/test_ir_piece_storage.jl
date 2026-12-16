using Test, ForwardDiff
import Titan.TimeRays as Rays
include("../scripts/ir_characteristics.jl")
include("../scripts/ir_piece_storage.jl")
include("../scripts/ir_flight.jl")
const CT=Characteristics

function compare_sweep(geo,old,chi,q,h)
    T=eltype(q)
    g=geo.disk
    a,b=CT.Field(g,T),CT.Field(g,T)
    p,r=CT.Pressure(geo,T),CT.Pressure(geo,T)
    CT.advance!(a,old,g,chi,q,h,1.;pressure=p,projection=Val(:moment))
    IRPieceStorage.advance!(b,old,g,chi,q,h,1.;pressure=r,projection=IRFlight.Cache())
    @test length(b.pieces)<=length(old.pieces)+length(old.ends)
    for (x,y,keys) in ((a,b,(:energy,:average,:power_c,:ends,:pieces)),(p,r,(:terminal,:average)))
        for key in keys
            @test reinterpret(UInt8,getproperty(x,key))==reinterpret(UInt8,getproperty(y,key))
        end
    end
    a
end

@testset "Exact storage and fixed-flight coefficients" begin
    geo=Rays.geometry([0.,0.5,1.,2.,4.])
    g=geo.disk
    old=CT.Field(g)
    @test_throws ArgumentError IRPieceStorage.reserve!(old,old)
    @test_throws ArgumentError IRPieceStorage.reserve!(old,CT.Field(g;spacing=0.25))
    @test_throws ArgumentError IRPieceStorage.reserve!(old,CT.Field(Rays.disk([0.,1.,2.])))
    # Build a nonuniform history including zero, thin and thick opacity.
    chi=[0.,1e-10,1.,100.]
    q=[1.,2.,0.,4.]
    for h in (0.1,0.2,0.5,0.125)
        old=compare_sweep(geo,old,chi,q,h)
    end
    saved=copy(old.pieces)
    for L in unique(g.length), h in (prevfloat(L),L,nextfloat(L),9.)
        compare_sweep(geo,old,chi,q,h)
        compare_sweep(geo,old,ForwardDiff.Dual.(chi,1.),ForwardDiff.Dual.(q,-1.),h)
    end
    @test old.pieces==saved
end
