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

@testset "Opaque H₂ segments retain both mean weights" begin
    @test ceil(1075*log(big(2))) == 746
    @test Float64(exp(-big(746))) == 0.0
    @test H2Lines._weights(745.0)[1] == nextfloat(0.0)
    @test !H2Lines._opaque_profile(1.,prevfloat(746.),1.)
    @test !H2Lines._opaque_profile(-2.,747.,1.)
    @test !H2Lines._opaque_profile(1.,big"746.0",1.)
    for t in (746.,nextfloat(746.),1e4,2.0^54,floatmax(),Inf)
        @test H2Lines._opaque_weights(t) === H2Lines._weights(t)
    end
    for (α,c) in ((1.,746.),(-1.,747.),(-254.,1000.),(1e5,1e6)), diag in (true,false)
        @test H2Lines._opaque_profile(α,c,1.)
        function sweep(mode)
            I = reshape([0.,1.,3.,0.5],:,1)
            D = copy(I)
            moments = H2Lines._bins!(I,D,1,1,4,[0.,0.01,0.9,1.],fill(0.25,4),1.,α,0.3,c,
                0.2,H2Lines._weights(c)...,1.,0.,0.,Val(diag),mode,0.)
            (I,D,moments)
        end
        @test isequal(sweep(Val(:opaque)),sweep(Val(:variable)))
    end
end

@testset "Opaque excess attenuation preserves both differences" begin
    for x in (745.,746.,1e7,floatmax()), d in (nextfloat(0.),1e-20,0.1,1.,746.,floatmax())
        e,q,w = H2Lines._weights(x)
        _,qd,wd = H2Lines._weights(d)
        reference = (-e*(d*qd),-d/(x+d)*(q-e+e*d*wd))
        @test H2Lines._attenuation_change(x,d,e,q,w) === reference
    end
end

@testset "Tiny signed H₂ depths retain the original arithmetic" begin
    h = H2Lines._UNIT_ROUNDING
    depths = [s*v for s in (-1.,1.) for v in
              (0.,nextfloat(0.),floatmin(),h/2,prevfloat(h),h,nextfloat(h),2h)]
    # Reproduce the unshortened thin-depth calculations, including the
    # signed zero of the excess when the line opacity vanishes.
    function series(t)
        w = evalpoly(t,H2Lines._W_SERIES)
        q = muladd(-t,w,1.0)
        (muladd(-t,q,1.0),q,w)
    end
    for t in depths
        @test H2Lines._weights(t) === series(t)
        for c in depths
            p,dd = last(H2Lines._W_SERIES),0.
            for i in length(H2Lines._W_SERIES)-1:-1:1
                dd = muladd(c,dd,p)
                p = muladd(t,p,H2Lines._W_SERIES[i])
            end
            @test H2Lines._mean_change(t-c,c,t,p,series(c)[3],0.) === (t-c)*dd
        end
    end
end

@testset "Population sweep on a uniformly thin profile" begin
    h = H2Lines._UNIT_ROUNDING
    edge = prevfloat(H2Lines._THIN_DEPTH)
    profile = [0.,nextfloat(0.),h/edge,0.1,0.5,1.]
    weights = [0.125,0.375,0.5,0.5,0.5,0.25]
    for c in (-edge,-h,0.,h,edge), α in (-2edge,-edge,-h,0.,h,edge,2edge)
        abs(c+α) < H2Lines._THIN_DEPTH || continue
        for t in α .* profile .+ c
            @test isequal(H2Lines._thin_weights(t),H2Lines._weights(t))
        end
        function sweep(mode)
            I = reshape([0.,1.,3.,0.5,5.,7.],:,1)
            moments = H2Lines._bins!(I,nothing,1,1,6,profile,weights,1.,α,0.3,c,
                0.2,H2Lines._weights(c)...,1.,0.,0.,Val(false),mode,0.)
            (I,moments)
        end
        @test isequal(sweep(Val(:thin)),sweep(Val(:variable)))
    end
end

@testset "Only shorten an entire profile with unit transmission" begin
    h = H2Lines._UNIT_ROUNDING
    unit = H2Lines._unit_profile
    @test unit(-2h,h,1.)  # both signed endpoints are on the limit
    @test !unit(-2h,nextfloat(h),1.) # centre cancels, wings exceed it
    @test !unit(nextfloat(h),0.,1.)
    @test !unit(-nextfloat(h),0.,1.)
    @test !unit(0.,0.,Inf)
    # Use the ordinary bin loop as a bitwise control. Compare both
    # intensity and both population inputs, including gain, underflow,
    # spontaneous emission and nonzero continuum.
    profile = [nextfloat(0.),0.01,0.125,0.5,0.25,0.15]
    weights = [0.25,0.5,0.5,0.5,0.5,0.25]
    for c in (-h,-h/2,0.,h/2,h), α in (-2h,-h,0.,nextfloat(0.),h,2h)
        unit(α,c,2maximum(profile)) || continue
        function result(shortcut,diagnostic=Val(false))
            I = reshape([0.,1.,3.,0.5,5.,7.],:,1)
            moments = H2Lines._bins!(I,zeros(6,1),1,1,6,profile,weights,2.,α,0.3,c,
                0.2,1.,1.,0.5,1.,0.,0.,diagnostic,shortcut,foldl(+,profile .* weights))
            (I,moments)
        end
        @test isequal(result(Val(:variable)),result(Val(:unit)))
        fast = result(Val(:unit))
        full = result(Val(:variable),Val(true))
        @test isequal(fast[1],full[1])
        @test isequal(fast[2][3:4],full[2][3:4])
    end
end

@testset "Continuum weights require identical rounded depths" begin
    same = H2Lines._continuum_profile
    # The spacings above and below a power of two differ by a factor of two.
    for c in (1.,-1.,1/16,-1/16)
        @test same(eps(c)/2*sign(c),c,1.)
        @test !same(nextfloat(eps(c)/2)*sign(c),c,1.)
        @test same(-eps(c)/4*sign(c),c,1.)
        @test !same(-nextfloat(eps(c)/4)*sign(c),c,1.)
    end
    @test !same(1.,Inf,1.)
    @test !same(0.,1.,Inf)
    @test !same(0.,BigFloat(1),1.)
    @test !same(1.,-1.,1.)  # cancellation at the peak

    profile = [nextfloat(0.),0.01,0.125,0.5,0.25,0.15]
    weights = [0.25,0.5,0.5,0.5,0.5,0.25]
    for c in (-2.,-0.01,-0.,0.,floatmin(),0.01,1.,100.,1e10),
        α in (0.,eps(c)/4,-eps(c)/4), diag in (true,false), S in (0.,3.)
        @test same(α,c,2maximum(profile))
        @test all(ϕ -> α*(ϕ*2.)+c == c,profile)
        function solve(mode)
            I = reshape([0.,1.,3.,0.5,5.,7.],:,1)
            D = copy(I)
            moments = H2Lines._bins!(I,D,1,1,6,profile,weights,2.,α,0.3,c,
                S,H2Lines._weights(c)...,1.,0.,0.,Val(diag),mode,0.)
            (I,D,moments)
        end
        @test isequal(solve(Val(:continuum)),solve(Val(:variable)))
    end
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

@testset "Opaque excess matches the general segment on either side of LTE" begin
    for c in (746.,1024.,1e8), a in (746.0 - c,-eps(c),0.,eps(c),0.125,c),
        S in (0.,c/2,c,2c), D in (-1.,0.,1.)
        H2Lines._opaque_profile(a,c,1.) || continue
        e,q,w = H2Lines._weights(c+a)
        ec,qc,wc = H2Lines._weights(c)
        generic = H2Lines._excess(D,1.,S,a,0.25,c,e,q,w,ec,qc,wc)
        fast = H2Lines._excess_opaque(D,1.,S,a,0.25,c,q,w,qc,wc)
        @test fast === generic
    end
end
