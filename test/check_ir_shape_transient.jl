# Time-varying emissivity with an exact solution on every discrete ray.
using Test
include("../scripts/ir_history_fit.jl")

# For q(t)=exp(rate*t), a photon a distance s away was emitted
# at t-s in units c=1. The solution over a chord is therefore a
# static formal integral at extinction chi+rate times exp(rate*t).
function varying(file,n,rate)
    g = Rays.disk(collect(0:n)./n)
    chi = ones(n)
    ref = steady_disk(g,chi .+ rate,ones(n))
    scale = exp(rate)
    exact_power = scale*ref.power[end]
    exact_E = scale.*ref.energy
    @test ref.defect <= 8*n*eps()
    for steps in (4,16,64), (method,sweep) in comparison_sweeps()
        dt = 1/steps
        h = copy(ref.history)
        mid,tr,bdf = similar(h),similar(h),similar(h)
        for i in 1:steps
            start = (i-1)*dt
            # Prescribe the source with the same TR-BDF2 temporal
            # quadrature as an externally specified linear emissivity.
            source = (exp(rate*start)+exp(rate*(start+GAMMA*dt)))/2
            sweep(Rays.field(g,mid),Rays.field(g,h),g,chi,fill(source,n),GAMMA*dt/2,0.)
            Rays.extrapolate!(tr,h,mid,1.)
            @test minimum(view(tr,:,1:2))>=0
            Rays.extrapolate!(bdf,h,tr,B_BDF)
            out = Rays.field(g,h)
            sweep(out,Rays.field(g,bdf),g,chi,fill(exp(rate*i*dt),n),C2*dt,0.)
            @test minimum(view(h,:,1:2))>=0
            i==steps || continue
            power = out.power_c[end]
            energy_L1 = sum(g.volume .* abs.(out.energy-exact_E))/sum(g.volume.*exact_E)
            ray_rel = maximum(abs,view(h,:,1:2)-scale*view(ref.history,:,1:2))/
                      (scale*maximum(view(ref.history,:,1:2)))
            edge = (power-exact_power)/exact_power
            @test all(isfinite,(edge,energy_L1,ray_rel))
            Experiment.append_row(file,(;n,steps,rate,method,exact_power,power,edge,energy_L1,ray_rel))
        end
    end
end

@testset "Rising and decaying sources on prescribed rays" begin
    file = only(ARGS)
    ispath(file) && error("Need fresh output")
    for rate in (-1.,1.), n in (8,16,32,64,128)
        varying(file,n,rate)
    end
end
