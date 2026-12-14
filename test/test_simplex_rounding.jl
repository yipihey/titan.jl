using Titan, Test, ForwardDiff
using Titan.PrimordialNet: unpack_species_softmax
using Titan.Residuals: _lr_flip!, _lr_species, _lresp_flip_mask

@testset "Response coordinates round trip through the neutral fraction" begin
    function roundtrip(x)
        n = length(x)
        mask = _lresp_flip_mask(x,n,n==6)
        z = _lr_flip!([one(eltype(x)),one(eltype(x)),x...],mask)
        collect(_lr_species(z,n,n==6,mask))[1:n]
    end
    # H+ and H2 from step 328, zone 2. Repeat the same rounding case
    # in the other flipped pairs, including the reversed order for He.
    for (a,b) in ((0.522145099759839,0.02814133203477479),
                  (0.5,0.125), (nextfloat(0.5),0.125), (prevfloat(1.),1e-30),
                  (0.75,0.25), (1.,0.))
        for n in (4,6)
            x = [a,b,b,a,a,b][1:n]
            @test roundtrip(x) == x
            J = ForwardDiff.jacobian(roundtrip,x)
            @test all(J[i,j] == (i==j) for i in 1:n, j in 1:n)
        end
    end
end

@testset "Chemical coordinates preserve the saved composition" begin
    # The first and third pairs moved away from their starting
    # values by the zero increment at step 280, zone 7 and zone 9.
    x = [0.47475710517123665, 0.026223779414278663,
         9.435204040481038e-5, 1.0013786467651021e-5,
         0.46153907604854955, 0.015685942801569083]
    function unpack(d)
        sp = unpack_species_softmax(x,d,true)
        [sp.xHp,sp.xH2,sp.xHep,sp.xHepp,sp.xDp,sp.xHD]
    end
    @test unpack(zeros(6)) == x
    noD = unpack_species_softmax(x[1:4],zeros(4),false)
    @test [noD.xHp,noD.xH2,noD.xHep,noD.xHepp] == x[1:4]
    @test (noD.xD,noD.xDp,noD.xHD) == (0.,0.,0.)

    # At the origin the positive map has slope one and the normalized
    # pair has derivative diag(x) - x*x'. Allow rounding the two products.
    J = ForwardDiff.jacobian(unpack,zeros(6))
    for j in 1:6, i in 1:6
        want = (i==j ? x[i] : 0.0) - (cld(i,2)==cld(j,2) ? x[i]*x[j] : 0.)
        @test abs(J[i,j]-want) <= 2eps(want)
    end
end

@testset "Chemical normalization away from the origin" begin
    # Evaluate the same positive weights in high precision. Exercise
    # both normalizations, including almost complete removal of a dominant
    # species and the trace-species guard.
    positive(d) = d>=0 ? 1+d+(d/(1+d))^2/2 : inv(1-d+(d/(1-d))^2/2)
    cases = ((0.5,0.25), (prevfloat(1.),1e-30), (1e-60,1e-250), (0.,0.))
    for (a,b) in cases, da in (-1e30,-8.,-2.,-1e-15,0.,1e-15,0.3,1e30), db in (-1.,0.,1.)
        result = unpack_species_softmax([a,b,a,b],[da,db,da,db],false)
        weights = [BigFloat(max(1-a-b,1e-300)),
                   BigFloat(max(a,1e-300))*positive(BigFloat(da)),
                   BigFloat(max(b,1e-300))*positive(BigFloat(db))]
        expected = Float64.(weights ./ sum(weights))
        got = [result.xH,result.xHp,result.xH2]
        @test all(isfinite,got) && all(>=(0),got) && iszero.(got)==iszero.(expected)
        # Twelve roundings cover the rational map, the two weights,
        # the changes about one, the reciprocal and final scaling.
        @test all(abs.(got .- expected) .<= 12 .* eps.(expected))
    end
end
