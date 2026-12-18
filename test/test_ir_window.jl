using Test
include("ir_causal_window.jl")

@testset "Window duration and failed requests" begin
    g=Rays.disk([0.,.75])
    w=RW.restore(g,1.,LightSlab[],1.)
    @test all(isnan,w.current.energy) && all(isnan,w.current.power_c)
    one=LightSlab(1.,[0.],[0.])
    small=LightSlab(2.0^-55,[0.],[0.])
    RW.advance!(w,small)
    @test w.remaining==1-1//big(2)^55
    @test RW.upper(w.remaining)==1.
    state=w.current
    pieces=copy(state.pieces)
    @test_throws ArgumentError RW.advance!(w,one)
    @test_throws DimensionMismatch RW.advance!(w,LightSlab(.5,[0.,0.],[0.]))
    @test_throws ArgumentError RW.advance!(w,LightSlab(.5,[-1.],[0.]))
    @test_throws DomainError RW.advance!(w,LightSlab(.5,[0.],[-100.]))
    @test w.current===state && state.pieces==pieces
    @test w.remaining==1-1//big(2)^55
    @test_throws ArgumentError RW.restore(g,1.,LightSlab[],Inf)
    @test_throws ArgumentError RW.restore(Rays.disk([0.,1.],2),1.,[one],1.)
    w=RW.restore(g,1.,LightSlab[],1.)
    RW.advance!(w,one)
    @test iszero(w.remaining)
    @test_throws ArgumentError RW.advance!(w,small)
end

@testset "Pulses on illuminated gas" begin
    # A single uniform-emission innermost shell, followed by transparent
    # shells of different widths, with a nonzero, time-dependent foreground.
    geo=Rays.geometry([0.,.125,.375,.625,1.])
    g=geo.disk
    for sign in (-1,1)
        slab(i)=LightSlab(1/64,zeros(4),
            [sign*(1<=i<=4),.01*(1+cos(i)),.015,.02])
        past=slab.(-95:0)
        future=slab.(1:64)
        old,next=CT.Field(g),CT.Field(g)
        function sweep!(dest,prior,s,pressure)
            CT.advance!(dest,prior,g,s.χ,s.q,s.h,1.;pressure,projection=Val(:moment))
        end
        for s in past
            sweep!(next,old,s,nothing)
            old,next=next,old
        end
        ref=CT.Pressure(geo)
        est=CT.Pressure(geo)
        reference_history=copy(past)
        background=RW.restore(g,1.,reference_history,.125)
        changed=RW.restore(g,1.,past,.125)
        @test length(changed.current.pieces)<length(old.pieces)
        any_difference=false
        for (i,s) in enumerate(future)
            if iszero(changed.remaining)
                background=RW.restore(g,1.,reference_history,.125)
                changed=RW.restore(g,1.,past,.125)
            end
            sweep!(next,old,s,ref)
            a=RW.advance!(changed,s;pressure=est)
            push!(past,s)
            push!(reference_history,LightSlab(s.h,s.χ,[0.;s.q[2:end]]))
            b=RW.advance!(background,last(reference_history))
            @test isequal(a.power_c,next.power_c)
            for k in 2:4
                i*s.h<=([.375,.625,1.][k-1]-.125) &&
                    @test a.power_c[k+1]==b.power_c[k+1]
            end
            any_difference|=a.power_c[end]!=b.power_c[end]
            for (x,y) in ((a.energy,next.energy),(a.average,next.average),
                          (est.terminal,ref.terminal),(est.average,ref.average))
                @test maximum(abs,x.-y)<=length(past)*eps(1.)
            end
            old,next=next,old
        end
        @test any_difference
    end
end
