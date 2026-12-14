# Compare AD on the real sweep with independent high-precision
# integration of the old shape and its incident and emitted modes.
using Test
using ForwardDiff
include("../scripts/ir_history_fit.jl")

function fixture(t)
    # One chord split in four, with two radial cells in each direction.
    # A zero-area second chord fills the triangular storage layout.
    L = [0.75,0.5,0.25]
    x = [0.125+0.75t,0.625-0.25t]
    Q = [0.2-0.1t,0.4+0.125t]
    M = [0.6 0.48;0.2 0.9;0.3 0.2]
    L,x,Q,M
end

function integrated(t,fit)
    L,x,Q,M = fixture(t)
    w(z) = -expm1(-z)/z
    v(z) = (1-w(z))/z
    h = big"0.375"
    J = big"0.75"
    exit(B,m,d) = exp(-d)*(m-v(d)*B)/w(d) + w(d)*B
    incident(B,m,d) = (m-v(d)*B)/w(d)
    means,values = BigFloat[],[J]
    # At a common boundary solve for a single time derivative
    # by interpolating the mismatch at rates zero and one.
    for (j,(k,d)) in enumerate(((2,1),(1,1),(1,2),(2,2)))
        X,Y,A = x[k]*L[k],L[k]/h,Q[k]*L[k]
        m = M[k,d]
        if fit
            function mismatch(rate)
                prev = if j==1
                    big"0.75"
                else
                    p,s = ((2,1),(1,1),(1,2))[j-1]
                    exit((Q[p]-rate)*L[p],M[p,s],x[p]*L[p])
                end
                incident(A-rate*L[k],m,X)-prev
            end
            rate = mismatch(0)/(mismatch(0)-mismatch(1))
            B = A-rate*L[k]
            if incident(B,m,X)<0
                B = m/v(X)
            elseif exit(B,m,X)<0
                B = exit(0,m,X)/(exit(0,m,X)-exit(1,m,X))
            end
        else
            B = min(A,m/v(X))
        end
        a = X+Y
        g = exp(-X)*w(Y)
        old = incident(B,m,X)*g + B*(w(a)-g)/X
        Jnew = exp(-a)*J + w(a)*A + Y*old
        push!(means,(J-Jnew+A+Y*m)/a)
        push!(values,Jnew)
        J = Jnew
    end
    [means;values[4]-values[2];values[5]-values[1]]
end

function actual(t,fit,bath)
    L,x,Q,M = fixture(t)
    grid = Rays.Disk([1.,0.],[2L[1],2L[2]],L)
    saved = Rays.field(grid,hcat(M .- bath,zero(M)))
    out = Rays.field(grid,zeros(typeof(t),3,4))
    sweep = fit ? fit_sweep! : shaped_sweep!
    sweep(out,saved,grid,x,Q .- bath.*x,0.375,0.75-bath,bath)
    [out.inward[2]+bath,out.inward[1]+bath,out.outward[1]+bath,out.outward[2]+bath,
     out.power_c[2],out.power_c[3]]
end

@testset "Fixed-branch directional response" begin
    @test ForwardDiff.derivative(t->ray_weights(t)[1],0.)==-0.5
    @test ForwardDiff.derivative(t->ray_weights(t)[2],0.)==-1/6
    setprecision(BigFloat,256) do
        # Test the absolute sensitivity of the ramp integral at low
        # optical depth as well as the log-depth sensitivity used in
        # positive opacity changes. The integral has slope -1/6 at zero.
        for x in (1e-18,1e-14,1e-10,1e-6,0.1,0.5,1.,1e4)
            t = BigFloat(x)
            exact = Float64((2-t-(2+t)*exp(-t))/t^3)
            slope = ForwardDiff.derivative(d->ray_weights(d)[2],x)
            @test isfinite(slope)
            @test abs(slope-exact)<=64eps()*abs(exact)
            println((;x,slope,exact,absolute=abs(slope-exact),scaled=x*abs(slope-exact)))
        end
        δ = big(2.)^(-64)
        for fit in (false,true), bath in (0.,0.25,1.)
            ref = Float64.(integrated(big"0.0",fit))
            slope = Float64.((integrated(δ,fit)-integrated(-δ,fit))/(2δ))
            y = actual(0.,fit,bath)
            dy = ForwardDiff.derivative(t->actual(t,fit,bath),0.)
            # Scale by the entire unit-size output and derivative. The
            # formal integral traverses four segments with cancellation.
            err = maximum(abs,y-ref)
            grad = maximum(abs,dy-slope)
            println((;fit,bath,err,grad))
            @test err <= 64eps()*maximum(abs,ref)
            @test grad <= 256eps()*maximum(abs,slope)
        end
    end
end
