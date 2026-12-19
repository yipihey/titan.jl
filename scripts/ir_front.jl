# Multiple implicit radiation steps in the same static sphere. No gas
# evolution or hydrodynamic checkpoints. Use the weighted solver.
include("ir_sphere.jl")
using Titan.Trbdf2: GAMMA, B_BDF, C2

# Write Z=(1+hL)^−1 for the BE propagator with h=γ Δt/2=c₂ Δt
# and linear transport operator L. With constant source S a full
# TR-BDF2 step is [a Z² - (a-1) Z] I_old + h [Z + a Z²] S,
# a = 2(1+B). Propagate the polynomial multiplying h S. Use extra
# precision here because its coefficients alternate in sign.
function tr_kernel(step)
    a = 2*(1+BigFloat(B_BDF))
    c = BigFloat[]
    for _ in 1:step
        d = zeros(BigFloat,length(c)+2)
        d[1],d[2] = 1,a
        for k in eachindex(c)
            d[k+1] -= (a-1)*c[k]
            d[k+2] += a*c[k]
        end
        c = d
    end
    c
end

function propagation(x,c)
    term = exp(-x)
    value = term*c[1]
    for j in 2:length(c)
        term *= x/(j-1)
        value += term*c[j]
    end
    Float64(value)
end

# A BE step inserts rate*I_old in the effective source. Repeating it
# convolves the exponential propagator along the same path. Thus a
# source at distance s contributes exp(-tau*s) times the Poisson sum
# exp(-rate*s) sum((rate*s)^m/m!, m=0..step-1). This solution uses no
# shell or angular discretization. Compare at the same physical clock.
function front_reference(tau,core,rate,step,order;tr=false)
    d = collect(1:order-1)
    q = eigen(SymTridiagonal(zeros(order),d./sqrt.(4 .* d.^2 .- 1)))
    u = (1 .+ q.values)./2
    w = q.vectors[1,:].^2
    b,r = 0.25,0.5
    time = step/rate
    discrete = physical = 0.
    coefficients = tr ? tr_kernel(step) : ones(step)
    inverse_h = tr ? BigFloat(rate)/C2 : rate
    # At the moving front the overlap changes branch when s=t hits
    # one end of the emitting chord. Split this kink before quadrature.
    cut = abs(time^2-(r^2-b^2))/(2time)
    edges = cut<b ? (0.,cut,b) : (0.,b)
    for (lo,hi) in zip(edges,Base.tail(edges)), i in eachindex(u)
        z = lo+(hi-lo)*u[i]
        start = sqrt(r^2-b^2+z^2)-z
        scale = core*w[i]*(hi-lo)*z/(2r^2)
        physical += scale*exp(-tau*start)*(-expm1(-tau*clamp(time-start,0.,2z)))
        for j in eachindex(u)
            s = start+2z*u[j]
            value = propagation(inverse_h*s,coefficients)
            discrete += scale*w[j]*2z*tau*exp(-tau*s)*value
        end
    end
    discrete,physical
end

function front_report(sizes=(16,32,64,128,256))
    header = true
    core = 100.
    for n in sizes, tau in (4.,16.), rate in (4,8,16)
        history = bath_state(n,tau,0.,false;transient_ir=true).st
        for step in 1:rate
            history,measured = sphere(n,tau;core,history,rate)
            be,physical = front_reference(tau,core,rate,step,32)
            a,b = front_reference(tau,core,rate,step,16)
            row = (;n,tau,core,rate,step,time=step/rate,be,physical,quad=max(abs(a-be),abs(b-physical)),
                   measured...)
            header && println(join(keys(row),','))
            header = false
            println(join(values(row),','))
            measured.min_I>=0 && all(isfinite,values(row)) || error("Invalid angular stage")
        end
        flush(stdout)
    end
end
abspath(PROGRAM_FILE)==(@__FILE__) && front_report()
