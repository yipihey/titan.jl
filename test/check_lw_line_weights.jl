# Compare the opt-in solver's actual projection coefficients against
# the independent instrumented replays on every recorded signed vector.
using Test, Titan

function match_weights(path,depth)
    header,lines...=readlines(joinpath(path,"depth.csv"))
    vectors=readlines(joinpath(path,"defects.csv"))
    @test length(vectors)==length(lines)>0
    fields=Tuple(Symbol.(split(header,',')))
    history=Vector{Float64}[]
    count=zeros(Int,3)
    for (line,residual) in zip(lines,vectors)
        row=NamedTuple{fields}(split(line,','))
        row.iteration=="1" && empty!(history)
        r=parse.(Float64,split(residual,','))
        n=parse(Int,row.depth)
        a,b=parse(Float64,row.a),parse(Float64,row.b)
        @test 0<=n<=min(depth,length(history))
        if n==2
            @test Titan.Trbdf2._line_weights(r,history[end],history[end-1])==(a,b)
        elseif n==1
            @test Titan.Trbdf2._line_secant_weight(r,history[end])==a && iszero(b)
        else
            @test iszero(a) && iszero(b)
        end
        count[n+1]+=1
        push!(history,r)
    end
    @test count[depth+1]>0
    count
end

@testset "Coupled cloud H₂ projection coefficients" begin
    for depth in 1:2
        counts=match_weights(joinpath(only(ARGS),"d$depth"),depth)
        println("depth=$depth counts=$counts")
    end
end
