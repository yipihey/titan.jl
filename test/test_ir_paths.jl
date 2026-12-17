using Test
include("ir_path_resolution.jl")

@testset "Half-chord subdivision" begin
    # Two input cells cross the turn. The subintervals of the inward
    # profile run in the reverse order in memory.
    g=Rays.disk([0.,1.5])
    @test only(g.length)==1.
    data=[0. 3. 0. 0.]
    split=split_history(data,g,[0.],[4.],1.,4,true)
    @test split[:,1]==[.75,.25,-.25,-.75] # total mean 1, limited ramp
    @test split[:,2]==[1.5,2.5,3.5,4.5]
    @test split_history(data,g,[0.],[4.],1.,4,false)==repeat(data,4,1)
    for x in (0.,1e-12,1.,100.,1e15), p in (2,4,16)
        # Exercise the high/low split on widely separated optical lengths.
        original=[0.25 0.75 2.0^-60 -2.0^-57]
        fine=split_history(original,g,[x],[4.],1.,p,true)
        for d in 1:2
            means=big.(fine[:,d]).+fine[:,d+2]
            @test minimum(means)>=-1
            expected=big(original[1,d])+original[1,d+2]
            # Each original mean is distributed as pairs of binary64
            # words. Compare after rounding once at the original scale.
            @test Float64(sum(means)/p)==Float64(expected)
        end
    end
end

@testset "Steady emission and TR-BDF2 quadrature" begin
    # In vacuum with constant emissivity, zero incoming light and
    # stationary initial data, J grows linearly with path length.
    g=Rays.disk([0.,1.5])
    chi=[0.]
    q=[2.]
    original=[1. 3. 0. 0.]
    for p in (1,2,4,8)
        initial=split_history(original,g,chi,q,0.,p,true)
        exact=4*only(g.area)
        for bins in (1,4)
            power,mean,low=trajectory(initial,g,chi,q,0.,p,Val(true),[0.01,1.,3.]./C_LIGHT,bins)
            @test low>=0
            # Each pass visits 2p pieces. Allow one rounding per
            # multiply/add of a source and transmitted contribution.
            for a in (only(power),only(mean))
                @test abs(a-exact)<=8*p*bins*eps(exact)
            end
        end
    end
end
