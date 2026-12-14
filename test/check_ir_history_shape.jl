using Test
include("../scripts/ir_history_fit.jl")

# Independent formal integral of a manufactured old profile at 256 bits.
# Old profile = A exp(-x*u) + B (1-exp(-x*u))/x, u in [0,1].
function reference_segment(I,M,Q,x,y)
    I,M,Q,x,y = BigFloat.((I,M,Q,x,y))
    w(t) = iszero(t) ? one(t) : -expm1(-t)/t
    v(t) = iszero(t) ? one(t)/2 : (1-w(t))/t
    B = min(Q,M/v(x))
    A = (M-B*v(x))/w(x)
    a = x+y
    atten = exp(-x)*w(y)
    ramp = iszero(x) ? v(a) : (w(a)-atten)/x
    J = exp(-a)*I + Q*w(a) + y*(A*atten+B*ramp)
    mean = (I-J+Q+y*M)/a
    Float64(J),Float64(mean)
end

function check_segment()
    worst = 0.
    for x in (0.,1e-14,1e-5,0.49,0.5,1.,10.,1e4,1e12),
        y in (1e-12,0.01,0.5,2.,50.,1e8),
        (I,M,Q) in ((0.,0.,1.),(1.,0.,0.),(0.,1.,0.),(1.,2.,10.),(0.01,0.01,1.))
        exact = reference_segment(I,M,Q,x,y)
        J,m,δ = shaped_segment(I,M,Q,x,y,0.)
        @test min(m,J)>=0 && all(isfinite,(J,m,δ))
        scale = max(I,M,Q)
        # The conservation test scales with the gross terms, since
        # storage and extinction can almost cancel for a stiff step.
        denom = I+J+Q+x*m+y*(M+m)
        worst = max(worst,abs(δ+x*m+y*(m-M)-Q)/denom,
                    abs(J-exact[1])/scale,abs(m-exact[2])/scale)
        for bath in (0.,0.125)
            b,c,_ = shaped_segment(I-bath,M-bath,Q-x*bath,x,y,bath)
            worst = max(worst,abs(b+bath-exact[1])/scale,abs(c+bath-exact[2])/scale)
        end
    end
    @test worst<=64eps()
    println("segment max normalized error ",worst)
end

function sphere(file,n,steps)
    geo = Rays.geometry(collect(0:n)./n)
    g = geo.disk
    χ = ones(n)
    q = Float64.(collect(1:n) .<= n÷2)
    eq = steady_disk(g,χ,q)
    duration = 0.25
    dt = duration/(steps*C_LIGHT)
    exact = sum(g.volume .* q)*(-expm1(-duration))
    tail = 3n÷4+1:n
    for (method,sweep) in comparison_sweeps()
        for trial in (:steady,:on,:off)
            h = trial==:on ? zero(eq.history) : eq.history
            src = trial==:off ? zero(q) : q
            lowest = Inf
            for i in 1:steps
                h,out = frozen_step(geo,h,χ,src,dt,sweep)
                lowest = min(lowest,minimum(view(h,:,1:2)))
                i==steps || continue
                # At ct=1/4 a source change at r=1/2 cannot yet
                # affect r>3/4. The off solution is the complement.
                delta = trial==:on ? out.energy : out.energy-eq.energy
                target = trial==:steady ? 0. : trial==:on ? exact : -exact
                outer = sum(g.volume[tail] .* abs.(delta[tail]))/exact
                error = (sum(g.volume .* delta)-target)/exact
                flux = out.power_c[end]
                edge = flux - (trial==:on ? 0. : eq.power[end])
                row = (;n,steps,method,trial,lowest,flux,edge,outer,error)
                @test all(isfinite,(lowest,flux,edge,outer,error))
                if trial==:steady && method!=:constant
                    @test maximum(abs,delta)<=16*n*eps()
                    @test abs(edge)<=16*n*eps()
                end
                Experiment.append_row(file,row)
            end
        end
    end
end

@testset "Angular history reconstruction" begin
    setprecision(check_segment,BigFloat,256)
    out = only(ARGS)
    ispath(out) && error("Expected a new output file")
    for n in (8,16,32,64,128), steps in (4,16)
        sphere(out,n,steps)
    end
end
