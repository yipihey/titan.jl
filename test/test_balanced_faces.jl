using Test, Titan, ForwardDiff, LinearAlgebra
include("balanced_faces.jl")

@testset "Mass in the multicomponent isotope flux" begin
    r = [0.,1.,2.,4.,8.,16.]
    rc = (r[1:end-1].+r[2:end])./2
    n = length(rc)
    function evaluate(y,u)
        F = similar(y, length(AA), n)
        balanced_faces!(F,y,r,rc,u,n)[:,2:n]
    end
    for v in (-1.,1.)
        u = fill(v,n+1)
        # A varying composition with exactly constant total mass.
        P = zeros(length(AA),n)
        P[2,:] = [1.e-18,1.e-7,7.e-6,1.e-5,1.e-5]
        P[3,:] = [1.e-5,9.e-6,4.e-6,0.,3.e-6]
        P[4,:] .= 0.06
        P[1,:] = 1 .- vec(AA'*P)
        for Y in (P, P.*[1. 1.0003 1. 0.999 1.], reverse(P,dims=2),
                  fill(1.e-250,size(P)), P.*1.e-200, zeros(size(P)))
            F = evaluate(Y,u)
            for j in 2:n
                k = v>=0 ? j-1 : j
                for i in eachindex(AA)
                    lo,hi = minmax(Y[i,j-1],Y[i,j])
                    @test lo<=F[i,j-1]<=hi
                end
                # One spacing per isotope in each of the two sums.
                @test abs(dot(AA,F[:,j-1])-dot(AA,Y[:,k]))<=2length(AA)*eps(dot(AA,Y[:,k]))
            end
            @test all(isfinite,ForwardDiff.jacobian(y->evaluate(y,u),Y))
        end
        # Linear composition exchange, moving equal mass between p and d.
        function line(m)
            Y = zeros(typeof(m),length(AA),n)
            Y[1,:] = 1 .- m.*rc
            Y[2,:] = m.*rc./2
            evaluate(Y,u)
        end
        for j in 3:n-1
            @test line(1/32)[1,j-1]≈1-r[j]/32
            @test ForwardDiff.derivative(m->line(m)[1,j-1],1/32)≈-r[j]
        end
        # Exercise cross-species derivatives away from switching points.
        # The first two species both grow outwards and the third declines.
        # A change in the third gradient must reach the first two faces.
        function exchange(t)
            Y = zeros(typeof(t),length(AA),n)
            Y[1,:] = [0.1,0.2,0.33,0.5,0.7]
            Y[2,:] = [0.001,0.025,0.04,0.09,0.16]
            Y[3,:] = [0.1,0.09,0.08+t,0.04,0.01]
            evaluate(Y,u)[:,2]
        end
        # Centered differences have truncation O(h²) and rounding O(eps/h).
        h = cbrt(eps())*0.01
        analytic = ForwardDiff.derivative(exchange,0.)
        numeric = (exchange(h)-exchange(-h))/(2h)
        @test abs(analytic[1])>0
        @test analytic≈numeric rtol=sqrt(eps())
        @test dot(AA,analytic)≈(v<0 ? AA[3] : 0.) atol=length(AA)*eps()
    end
end
