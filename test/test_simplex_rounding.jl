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

@testset "Simplex common-mode decoupling at small neutral complement and ceiling wall" begin
    remap = Titan.NewtonKrylov._remap_simplex_pair
    wall  = Titan.NewtonKrylov.SIMPLEX_COMP_WALL
    clamp_pair = Titan.Residuals._clamp_simplex_pair

    # 1. Exact zero and 1e-15 tiny-step preservation
    @test remap(1.0e-4, 0.9998, 0.0, 0.0, false, false) == (0.0, 0.0)
    d1_tiny, d2_tiny = remap(0.25, 0.5, 1.0e-15, -2.0e-15, false, false)
    @test isapprox(d1_tiny, 1.0e-15; rtol = 1.0e-12)
    @test isapprox(d2_tiny, -2.0e-15; rtol = 1.0e-12)

    # 2. Exact α -> 0+ ForwardDiff tangent consistency across interior c0 down to 1e-13
    for c0 in (0.5, 1.0e-4, 1.0e-9, 1.0e-13)
        x1 = 1.0e-4 * (1.0 - c0)
        x2 = (1.0 - c0) - x1
        x0_vec = [x1, x2, x1, x2]
        J0 = ForwardDiff.jacobian(d -> begin
            sp = unpack_species_softmax(x0_vec, d, false)
            [sp.xHep, sp.xHepp]
        end, zeros(4))[:, 3:4]
        for (δ1, δ2) in ((15.0, 15.00024), (-50.0, -49.9), (0.3, -1.2))
            α = 1.0e-7
            r1, r2 = remap(x1, x2, α * δ1, α * δ2, false, false)
            sp = unpack_species_softmax(x0_vec, (0.0, 0.0, r1, r2), false)
            slope_num = ([sp.xHep, sp.xHepp] .- [x1, x2]) ./ α
            slope_ad  = J0 * [δ1, δ2]
            @test isapprox(slope_num, slope_ad; rtol = 1.0e-5, atol = 10.0 * eps(1.0) / α)
        end
    end

    # 3. SIMPLEX_COMP_WALL ceiling: unfeasible common-mode ionization push dbar >> 1
    #    must not crush the He+ <-> He++ ratio mode δ2 - δ1.
    x1_w, x2_w = clamp_pair(1.0165e-4, 1.0 - 1.0165e-4, 1.0e-250)
    @test 1.0 - x1_w - x2_w == wall
    Δ = 2.4e-4
    for d_common in (12.0, 3000.0)
        r1, r2 = remap(x1_w, x2_w, d_common - Δ, d_common, false, false)
        sp = unpack_species_softmax([0.5, 0.1, x1_w, x2_w], (0.0, 0.0, r1, r2), false)
        x1_n, x2_n = clamp_pair(sp.xHep, sp.xHepp, 1.0e-250)
        @test isapprox((x1_n / x2_n) / (x1_w / x2_w), exp(-Δ); rtol = 1.0e-5)
        @test wall <= (1.0 - x1_n - x2_n) <= wall + 2.0 * eps(1.0)
    end

    # 4. Multi-decade recombination wake-up out of SIMPLEX_COMP_WALL preserves both
    #    linear c0 wake-up and uncrushed He+ <-> He++ ratio update.
    dbar_rec = -1.0e9
    r1_rec, r2_rec = remap(x1_w, x2_w, dbar_rec + 0.10, dbar_rec, false, false)
    sp_rec = unpack_species_softmax([0.5, 0.1, x1_w, x2_w], (0.0, 0.0, r1_rec, r2_rec), false)
    @test isapprox(sp_rec.xHe, wall * (1.0 + 1.0e9); rtol = 1.0e-4)
    @test isapprox((sp_rec.xHep / sp_rec.xHepp) / (x1_w / x2_w), Titan.Residuals.posmap(0.10); rtol = 1.0e-4)
end
