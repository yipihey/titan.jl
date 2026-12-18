# julia --project="$H" -t1 test/test_remainder_solve.jl
using Test, Titan
include("remainder_solve.jl")

@testset "Nearest valid tail for a fixed binary64 energy" begin
    for e in (-960,-100,0,35,700), h in (1.,1.5), i in -2:2
        hi=nextfloat(ldexp(h,e),i)
        unit=eps(hi)
        for lo in (0.,unit/4,-unit/4), offset in (-2.,-.5,-.125,0.,.125,.5,2.)
            @test hi+lo==hi
            shift=unit*offset
            target=lo+shift
            tail=tail_root(hi,lo,shift)
            @test hi+tail==hi
            if target==tail
                @test hi+target==hi
            else
                # A one-spacing move closer to the desired root must
                # leave the interval rounding to the original high word.
                @test hi+nextfloat(tail,signbit(shift) ? -1 : 1)!=hi
                @test abs(target-tail)<=abs(shift)
            end
        end
    end
end
