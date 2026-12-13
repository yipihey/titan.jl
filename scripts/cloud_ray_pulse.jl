# Compare the time-resolved radiation history with the characteristic
# solution of the same benchmark as cloud_ir_pulse.jl. Units R=c=1.
include("cloud_time_rays.jl")
import .CloudTimeRays as Rays

pulse(r) = max(1-4r^2,0.)^2

function exact_mean(r,t,τ)
    # Uniform solid angle. The squared distance s² to the upstream
    # position is uniform on [(r-t)²,(r+t)²]. Integrate the polynomial
    # over the part inside the emitting half sphere.
    a,b = (r-t)^2,(r+t)^2
    a>=0.25 && return 0.
    b==a && return pulse(sqrt(a))*exp(-τ*t)
    lo,hi = 1-4a,max(1-4b,0.)
    exp(-τ*t)*((min(0.25,b)-a)/(b-a))*(lo^2+lo*hi+hi^2)/3
end

function ray_pulse(n,steps,τ)
    n>=8 && steps%4==0 || error("Need quarter-crossing samples")
    r = collect(0:n)./n
    g = Rays.disk(r)
    mid = (r[1:end-1]+r[2:end])/2
    chi,emit = fill(τ,n),zeros(n)
    a,b = Rays.isotropic(g,pulse.(mid)),Rays.isotropic(g,zeros(n))
    h = 1/steps
    initial = sum(g.volume.*a.energy)
    escaped = absorbed = worst = 0.
    samples = NamedTuple[]
    for i in 1:steps
        Rays.advance!(b,a,g,chi,emit,h,0.)
        escaped += h*b.power_c[end]
        remaining = 0.
        for k in 1:n
            remaining += g.volume[k]*b.energy[k]
            worst = max(worst,abs(Rays.balance(g,a,b,chi,emit,h,k))/g.volume[k])
        end
        absorbed += h*τ*remaining
        if i%(steps÷4)==0
            t = i/steps
            exact = exact_mean.(mid,t,τ)
            difference = abs.(b.energy.-exact)
            row = (;n,steps,τ,t,first=b.energy[1],first_exact=exact[1],
                   min_excess=minimum(b.energy),peak_error=maximum(difference),
                   volume_l1=sum(g.volume.*difference)/initial,
                   remain=remaining/initial,escape=escaped/initial,absorption=absorbed/initial,
                   relative_gap=(remaining+escaped+absorbed-initial)/initial,
                   worst_shell=worst)
            push!(samples,row)
        end
        a,b = b,a
    end
    samples
end

function pulse_history(io)
    header = true
    for n in (16,32,64,128,256), steps in (n,4n)
        for row in ray_pulse(n,steps,1e-7)
            header && println(io,join(keys(row),","))
            header = false
            println(io,join(values(row),","))
        end
    end
end
abspath(PROGRAM_FILE)==(@__FILE__) && pulse_history(stdout)
