# Multiple implicit radiation steps in the same static sphere. No gas
# evolution or hydrodynamic checkpoints. Use the f11b6ccc parent solver.
include("ir_sphere.jl")

# A BE step inserts rate*I_old in the effective source. Repeating it
# convolves the exponential propagator along the same path. Thus a
# source at distance s contributes exp(-tau*s) times the Poisson sum
# exp(-rate*s) sum((rate*s)^m/m!, m=0..step-1). This solution uses no
# shell or angular discretization. Compare at the same physical clock.
function front_reference(tau,core,rate,step,order)
    d = collect(1:order-1)
    q = eigen(SymTridiagonal(zeros(order),d./sqrt.(4 .* d.^2 .- 1)))
    u = (1 .+ q.values)./2
    w = q.vectors[1,:].^2
    b,r = 0.25,0.5
    time = step/rate
    be = physical = 0.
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
            term = exp(-rate*s)
            value = term
            for m in 1:step-1
                term *= rate*s/m
                value += term
            end
            be += scale*w[j]*2z*tau*exp(-tau*s)*value
        end
    end
    be,physical
end

function front_report(sizes=(16,32,64,128,256))
    header = true
    core = 100.
    for n in sizes, tau in (4.,16.), rate in (4,8,16)
        history = bath_state(n,tau,0.,false;transient_ir=true).st
        for step in 1:rate
            history,measured = sphere(n,tau;core,shape=true,history,rate)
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
