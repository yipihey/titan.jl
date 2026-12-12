# Included by the standalone H₂ tests. Integrate two constant-coefficient
# solutions independently, then subtract at high precision. Even when both
# depths are 1e-30, 384 bits can resolve their product against a unit field.
function reference_excess(D,Ic,S,a,j,c)
    function segment(incident,source,t)
        q = iszero(t) ? one(t) : -expm1(-t)/t
        w = iszero(t) ? one(t)/2 : (1-q)/t
        incident*exp(-t)+source*q, incident*q+source*w
    end
    full = segment(Ic+D,j+S,a+c)
    base = segment(Ic,S,c)
    Float64.(full .- base)
end

@testset "Excess intensity and path mean through absorbing and amplifying lines" begin
    setprecision(BigFloat,384) do
        for c in (-1.,-1/16,-1e-12,-1e-30,0.,1e-30,1e-12,1/128,1/64,prevfloat(1/16),1/16,nextfloat(1/16),0.5,1.,32.),
            a in (-2.,-c,-0.5c,-1e-12,-1e-30,0.,1e-30,1e-12,0.5c,c,2.),
            (D,Ic,B,j) in ((0.,1.,0.,0.),(0.,0.,1.,0.),(0.,1.,1.,0.),(1.,2.,3.,4.))
            S = iszero(c) ? B : abs(c)*B
            e,q,w = H2Lines._weights(a+c)
            ec,qc,wc = H2Lines._weights(c)
            y = H2Lines._excess(D,Ic,S,a,j,c,e,q,w,ec,qc,wc)
            ref = reference_excess(BigFloat.((D,Ic,S,a,j,c))...)
            for i in 1:2
                # Forming the second divided difference at the edge of
                # the original series could lose two factors of 64.
                @test isapprox(y[i],ref[i];rtol=64^2*eps())
            end
        end
    end
end
