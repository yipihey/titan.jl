# Resolve the time history along a single projected ray without changing
# the total distance, direction, material or the angular quadrature.
using Test
include("../scripts/cloud_ir_stationarity.jl")

function chord(n,steps)
    # One ray with unit area and unit length on each side of the
    # symmetry plane. Zero-area rays fill the triangular solver layout
    # but carry no energy or power. The first n entries are the real ray.
    grid = Rays.Disk([1.; zeros(n-1)],fill(2/n,n),fill(1/n,n*(n+1)÷2))
    geo = (;disk=grid)
    χ = ones(n)
    q = Float64.(collect(1:n) .<= n÷2)
    steady = steady_disk(grid,χ,q)
    exact = (-expm1(-1.))*exp(-0.5)
    @test steady.power[end] ≈ exact rtol=8eps()
    dt = 0.25/(steps*C_LIGHT)
    for init in (:steady,:dark)
        h = init == :steady ? steady.history : zero(steady.history)
        lowest = Inf
        for i in 1:steps
            h,out = frozen_step(geo,h,χ,q,dt)
            lowest = min(lowest,minimum(view(h,1:n,1:2)))
            if i == steps
                # The source occupies -1/2 < z < 1/2. No light can
                # reach the surface of the dark chord by ct = 1/4.
                flux = out.power_c[end]
                energy = sum(grid.volume .* out.energy)
                target = init == :steady ? 1-exact : -expm1(-0.25)
                @test lowest >= 0 && flux >= 0 && isfinite(energy)
                println(join((n,steps,init,lowest,flux,flux-(init==:steady ? exact : 0.),energy-target),','))
            end
        end
    end
end

@testset "Fixed ray and fixed source extent" begin
    println("half_segments,steps,initial,lowest,power_c,power_error_c,energy_error")
    for n in (2,4,8,16,32,64,128), m in (1,4,16)
        chord(n,m)
    end
end
