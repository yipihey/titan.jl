using Test
include("ir_path_merging.jl")

@testset "Retaining the cut through an attenuated signal" begin
    g=Rays.disk([0.,1.5])
    @test only(g.length)==1
    old=CT.Field(g;spacing=0.5)
    out=CT.Field(g;spacing=0.5)
    for i in eachindex(old.pieces)
        old.pieces[i]=CT.Piece(old.pieces[i].stop,1.,0.)
    end
    function power(f)
        CT.advance!(out,f,g,[1.],[0.],1.5,0.;projection=Val(:moment))
        out.power_c[end]/only(g.area)
    end
    # The incoming half crosses the turning point first. Only the
    # first half of its exit timeline can also reach the outer face.
    exact=-expm1(-1.5)/1.5
    @test abs(power(old)-exact)<=4eps(exact)
    protected=CT.Field(g;spacing=0.5)
    copyto!(protected.pieces,old.pieces)
    reduce_profile!(protected,MergeBudget(0.,fill((1.,0.),2)))
    @test length(protected.pieces)==4
    @test power(protected)==power(old)
    # The old means here coincide exactly. Their joins still matter
    # for approximating exp(-s) once the rays start moving.
    reduce_profile!(old,MergeBudget(0.,nothing))
    @test length(old.pieces)==2
    @test power(old)!=power(protected)
    println((;exact,with_cut=power(protected),without_cut=power(old)))
end

@testset "Linear profiles and the curvature estimate" begin
    for q in (0.,1.),chi in (0.,0.1,1.,100.),m in (-1.,0.,1.),s in (-1.,0.,1.)
        p=CT.Piece((2.,0.),m,s)
        @test magnitude(2.,p)==(s==0 || m!=0 ? 2abs(m) : 1.)
        bound=curvature(CT.origin,p,chi,q)
        f(x)=exp(-chi*x)*(m+s*(x-1))+q*(chi==0 ? x : -expm1(-chi*x)/chi)
        for x in (0.25,0.5,1.,1.5,1.75)
            chord=f(0.)*(1-x/2)+f(2.)*x/2
            # Two endpoints, interpolation and subtraction at unit scale.
            @test abs(f(x)-chord)<=bound+8eps()
        end
    end
end
