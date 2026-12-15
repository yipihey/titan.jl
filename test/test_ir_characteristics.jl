using Test, ForwardDiff
include("../scripts/cloud_ir_characteristics.jl")

# Integrate (t-s)*exp(-χ*s) over the emitting portion of each chord
# up to s=t. Projected area times this integral gives escaped energy.
function homogeneous(grid,k,t,χ)
    n=length(grid.volume)
    total=big"0.0"
    entry=1
    for j in 1:k
        L=sum(BigFloat,view(grid.length,entry:entry+n-j))
        l=sum(BigFloat,view(grid.length,entry:entry+k-j))
        a,b=L-l,min(L+l,t)
        if a<b
            primitive(s)=exp(-χ*s)*(1+χ*(s-t))/χ^2
            I=iszero(χ) ? (b-a)*(t-(b+a)/2) : primitive(b)-primitive(a)
            total+=grid.area[j]*I
        end
        entry+=n-j+1
    end
    Float64(total/(t*sum(view(grid.volume,1:k))))
end

function benchmark(file)
    ispath(file) && error("Need fresh output")
    levels=(0,32,128,512)
    absolute=Dict(x=>0. for x in levels)
    relative=copy(absolute)
    for n in (4,16), k in (n÷2,n), χ in (0.,1.,10.,100.), bins in (1,4,16,64),
        parts in levels
        spacing=parts==0 ? Inf : 1/parts
        grid=Rays.disk(collect(0.:1/n:1.))
        q=Float64.(collect(1:n).<=k)
        opacity=fill(χ,n)
        old,next=CT.Field(grid;spacing),CT.Field(grid;spacing)
        dt=1/bins
        exit=absorbed=0.
        for _ in 1:bins
            CT.advance!(next,old,grid,opacity,q,dt,0.)
            exit+=dt*last(next.power_c)
            absorbed+=dt*χ*sum(grid.volume.*next.average)
            @test all(p->p.mean>=abs(p.half),next.pieces)
            old,next=next,old
        end
        emitted=sum(grid.volume.*q)
        escaped=exit/emitted
        native=homogeneous(grid,k,1.,χ)
        defect=(exit+absorbed+sum(grid.volume.*old.energy))/emitted-1
        # Roundoff in a sum over bins of two angular reductions.
        @test abs(defect)<=64eps()*bins
        iszero(χ) && @test abs(escaped-native)<=64eps()*bins
        absolute[parts]=max(absolute[parts],abs(escaped-native))
        relative[parts]=max(relative[parts],abs(escaped-native)/native)
        Experiment.append_row(file,(;n,k,χ,bins,parts,escaped,native,error=escaped-native,defect,
                                     pieces=length(old.pieces)))
    end
    # Individual splitting errors can cancel on a coarser mesh.
    # Require refinement to reduce both worst errors across the suite.
    for err in (absolute,relative)
        @test all(err[a]>err[b] for (a,b) in zip(levels,Base.tail(levels)))
    end
end

@testset "Causal transport and absorption" begin
    # A top-hat incident pulse crosses two half paths of length 1.
    g=Rays.disk([0.,1.5])
    a,b=CT.Field(g),CT.Field(g)
    for (dt,source,flux) in ((0.125,1.,0.),(1.875,0.,0.),(0.25,0.,.5))
        CT.advance!(b,a,g,[0.],[0.],dt,0.;boundary=source)
        @test last(b.power_c)/only(g.area)+source==flux
        a,b=b,a
    end
    @test iszero(only(a.energy))
    @test_throws ArgumentError CT.advance!(b,b,g,[0.],[0.],.25,0.)
    @test_throws ArgumentError CT.Field(g;spacing=0.)
    @test_throws ArgumentError CT.advance!(b,CT.Field(g;spacing=.5),g,[0.],[0.],.25,0.)
    @test_throws ArgumentError CT.advance!(b,a,g,[-1.],[0.],.25,0.)
    @test_throws ArgumentError CT.advance!(b,a,g,[0.],[0.],.25,0.;direct_c=b.power_c)
    @test_throws DomainError CT.advance!(b,a,g,[0.],[-1.],.25,0.)

    # No lost segments even when the flight lengths differ by more
    # than the precision of a single time coordinate.
    g=Rays.disk([0.,1e-18,1.])
    a,b=CT.Field(g),CT.Field(g)
    CT.advance!(b,a,g,zeros(2),[1.,0.],4.,0.)
    @test b.energy[1]>0
    # The time-averaged outer power uses the three illuminated
    # time units out of four. Normalize by the steady source rate.
    @test last(b.power_c)/g.volume[1]≈.75
    @test CT.offset(CT.offset((1.,0.),(1e-18,0.)),(1.,0.))==(-1e-18,0.)

    # Fixed geometry and old profile. A Newton product must follow
    # the dependence on both extinction and the present emission.
    grid=Rays.disk([0.,.13,.36,1.])
    cold=CT.Field(grid)
    old=CT.Field(grid)
    CT.advance!(old,cold,grid,fill(.75,3),[1.,2.,3.],.42,1.)
    frozen=copy(old.pieces)
    function response(x)
        current=CT.Field(grid,eltype(x))
        CT.advance!(current,old,grid,x[1:3],x[4:6],.83,1.)
        vcat(current.energy,current.average,current.power_c[2:end])
    end
    x=[.3,1.,3.,.5,.6,.7]
    dx=[.8,-.3,.05,.1,-.1,.3]
    j=ForwardDiff.jacobian(response,x)
    h=cbrt(eps()) # balance second-order truncation and subtraction noise
    fd=(response(x+h*dx)-response(x-h*dx))/(2h)
    @test isapprox(j*dx,fd;rtol=32h^2)
    @test frozen==old.pieces
    # A pure bath deficit is transported with the same signed operator.
    # Both choices have positive total intensities, including at the edges.
    bright,dark=CT.Field(grid),CT.Field(grid)
    CT.advance!(bright,cold,grid,fill(2.,3),ones(3),1.,1.)
    CT.advance!(dark,cold,grid,fill(2.,3),-ones(3),1.,1.)
    @test dark.energy == -bright.energy
    @test dark.average == -bright.average
    @test dark.power_c == -bright.power_c
    fine=CT.Field(grid;spacing=.01)
    CT.advance!(fine,CT.Field(grid;spacing=.01),grid,x[1:3],x[4:6],.33,1.)
    e=CT.Exposure(grid;spacing=.01)
    @test_throws ArgumentError CT.evaluate!(CT.Trial(grid;spacing=.01),e,x[1:3],x[4:6],1.)
    CT.prepare!(e,fine,.075)
    @test length(e.input.pieces)<length(fine.pieces)
    function moments(x,compact)
        f=if compact
            CT.evaluate!(CT.Trial(grid,eltype(x);spacing=.01),e,x[1:3],x[4:6],1.)
        else
            CT.advance!(CT.Field(grid,eltype(x);spacing=.01),fine,grid,x[1:3],x[4:6],.075,1.)
        end
        vcat(f.energy,f.average,f.power_c)
    end
    @test isapprox(moments(x,true),moments(x,false);rtol=64eps())
    @test isapprox(ForwardDiff.jacobian(y->moments(y,true),x),
                   ForwardDiff.jacobian(y->moments(y,false),x);rtol=64eps())
    benchmark(only(ARGS))
end
