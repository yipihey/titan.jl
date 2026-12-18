using Test, ForwardDiff
include("../scripts/cloud_ir_memory.jl")

function integrate(f)
    g=f.grid
    idx=top=0
    E=zeros(length(g.area))
    for j in eachindex(g.area)
        n=length(g.area)
        top+=n-j+1
        for order in (n:-1:j,j:n), k in order
            idx+=1
            first=idx==1 ? 1 : f.ends[idx-1]+1
            start=CT.origin
            for i in first:f.ends[idx]
                p=f.pieces[i]
                @test start<p.stop
                E[k]+=g.area[j]*p.mean*CT.span(p.stop,start)
                start=p.stop
            end
            @test start==(g.length[top-(n-k)],0.)
        end
    end
    E./g.volume
end

@testset "Bounded transport" begin
    # A globally linear profile must survive a merge. Its integral
    # and both endpoints are exactly representable here.
    a=CT.Piece((.25,0.),.125,.125)
    b=CT.Piece((1.,0.),.625,.375)
    cost,p=CT.pair(CT.origin,a,b)
    @test cost==0. && p.mean==p.half==.5
    dark=CT.Piece((.25,0.),0.,0.)
    @test isinf(first(CT.pair(CT.origin,dark,b)))
    @test_throws ArgumentError CT.Layer(-1.,1)
    g=Rays.disk([0.,1.5])
    a,b=CT.Field(g),CT.Field(g)
    @test_throws ArgumentError CT.reduce_history!(a,0)
    CT.advance!(b,a,g,[0.],[0.],.125,0.;boundary=1.)
    @test_throws ErrorException CT.reduce_history!(b,1)
    # One segment contains an illuminated interval and a dark one.
    # Only that segment needs more than the requested single piece.
    CT.advance!(b,a,g,[0.],[0.],.125,0.;boundary=1.)
    CT.reduce_history!(b,1;reserve_fronts=true)
    @test b.ends==[2,3]
    @test CT.dark.(b.pieces)==[true,false,true]
    @test integrate(b)≈b.energy
    # A central pulse cannot reach the surface by t=.75. The memory
    # reduction must preserve the gap on every annulus.
    geo=Rays.geometry([0.,.1,.3,.6,1.])
    grid=geo.disk
    a,b=CT.Field(grid),CT.Field(grid)
    pressure=CT.Pressure(geo)
    for i in 1:50
        q=i<=4 ? [1.,0.,0.,0.] : zeros(4)
        CT.advance!(b,a,grid,zeros(4),q,.015,0.;pressure,projection=Val(:moment))
        CT.reduce_history!(b,8)
        @test length(b.pieces)<=8length(b.ends)
        @test last(b.power_c)==0.
        @test all(x->x.mean>=abs(x.half),b.pieces)
        @test isapprox(integrate(b),b.energy;rtol=64eps())
        @test all(0 .<= pressure.terminal .<= b.energy)
        @test all(0 .<= pressure.average .<= b.average)
        a,b=b,a
    end

    # Recover isotropic K=E/3 even on a graded grid. The medium,
    # initial intensity and illumination remain at equilibrium.
    a,b=CT.Field(grid),CT.Field(grid)
    for j in eachindex(a.pieces)
        a.pieces[j]=CT.Piece(a.pieces[j].stop,1.,0.)
    end
    κ=[1e17,120.,.2,0.]
    CT.advance!(b,a,grid,κ,κ,2.,0.;pressure,boundary=1.,projection=CT.Layer.(κ,2))
    @test maximum(abs.(pressure.average.-1/3))<64eps()
    @test maximum(abs.(pressure.terminal.-1/3))<64eps()
    @test all(isfinite,integrate(b))
    @test maximum(abs.(b.energy.-1.))<64eps()

    # Keep the subdivision geometry fixed within the derivative.
    # Check the pressure and power responses with absorption active.
    κ=[100.,1.,.5,.01]
    initial=CT.Field(grid)
    CT.advance!(a,initial,grid,κ,[.1,.2,.1,0.],.1,1.;projection=Val(:moment))
    CT.reduce_history!(a,8)
    e=CT.Exposure(grid)
    CT.prepare!(e,a,.33)
    projection=CT.Layer.(κ,4)
    function response(x)
        s=CT.Pressure(geo,eltype(x))
        f=CT.evaluate!(CT.Trial(grid,eltype(x)),e,x[1:4],x[5:8],1.;pressure=s,projection)
        vcat(f.energy,f.average,f.power_c,s.terminal,s.average)
    end
    x=vcat(κ,[.3,.7,.8,.2])
    dx=[.1,-.4,.1,.2,.3,-.7,.2,.3]
    h=cbrt(eps())
    fd=(response(x+h*dx)-response(x-h*dx))/(2h)
    @test isapprox(ForwardDiff.jacobian(response,x)*dx,fd;rtol=32h^2)
end
