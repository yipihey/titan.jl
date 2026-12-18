# Verify the entire response, including transparent output rows, against
# high precision direct propagation for prescribed segment depths.
using Titan
using ForwardDiff: jacobian
using LinearAlgebra: isposdef, Symmetric
using Test
include("ir_interface_kernel.jl")

function check_map(g,faces,scale)
    n=length(g.volume)
    depths = scale .* g.length
    direct(d) = response(g,exp.(-d),faces,1:n+1)
    reciprocal(d) = reciprocal_response(g,d,exp.(-d),faces;allrows=true)
    expected = setprecision(192) do
        Float64.(direct(BigFloat.(depths)))
    end
    actual = reciprocal(depths)
    old = direct(depths)
    square = reciprocal_response(g,depths,exp.(-depths),faces)
    @test actual[faces,:] == square == transpose(square)
    @test all(iszero,actual[1,:])
    @test isposdef(Symmetric(square))
    # A single entry sums at most one attenuation for each segment
    # in each of two directions on each ray. Allow one rounding per
    # add and multiply and one per exponential along those paths.
    bound = 2*(2n+1)*length(g.turn)*eps()
    @test maximum(abs,actual-expected) <= bound*maximum(abs,expected)
    if scale==1
        perturb(t) = depths .* (1 .+ t[1]) .+ t[2]
        a=jacobian(x->vec(direct(perturb(x))),zeros(2))
        b=jacobian(x->vec(reciprocal(perturb(x))),zeros(2))
        @test maximum(abs,a-b) <= bound*maximum(abs,a)
    end
    error(x) = maximum(abs,x-expected)/maximum(abs,expected)
    (;scale,bound,original=error(old),reciprocal=error(actual))
end

@testset "Reciprocal IR propagation" begin
    for rings in (1,3)
        g=IR.disk([0.,.2,.5,1.,1.6,2.,4.,9.],rings)
        for faces in ([2,4,6],[3,4,5,6,7],[7])
            for scale in (2.0^-70,1.,1.e4)
                println((;rings,faces=length(faces),check_map(g,faces,scale)...))
            end
        end
    end
end
