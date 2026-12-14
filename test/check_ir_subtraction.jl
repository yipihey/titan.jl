# Offline test only. Subtract the exact stationary field of a prescribed
# source, evolve the difference with no emission, then add the field back.
# Constant coefficients make this transformation exact in the continuum.
using Test
include("../scripts/cloud_ir_stationarity.jl")

function switch_on(n,m,subtract)
    geo = Rays.geometry(collect(0:n)./n)
    grid = geo.disk
    χ = ones(n)
    q = Float64.(collect(1:n) .<= n÷2)
    eq = steady_disk(grid,χ,q)
    h = zero(eq.history)
    duration = 0.25
    dt = duration/(m*C_LIGHT)
    if subtract
        steady,_ = frozen_step(geo,h,χ,zero(q),dt)
        @test iszero(steady)
        h = -eq.history
    end
    lowest = Inf
    for step in 1:m
        h,field = frozen_step(geo,h,χ,subtract ? zero(q) : q,dt)
        for d in 1:2, i in axes(h,1)
            I = subtract ? (h[i,d]+eq.history[i,d])+(h[i,d+2]+eq.history[i,d+2]) :
                           h[i,d]+h[i,d+2]
            lowest = min(lowest,I)
        end
        if step == m
            E = subtract ? field.energy+eq.energy : field.energy
            P = field.power_c[end]+(subtract ? eq.power[end] : 0.)
            # In the continuum no photon from r<1/2 can cross 3/4 by
            # ct=1/4. All energy emitted and not absorbed stays inside.
            exact = sum(grid.volume .* q)*(-expm1(-duration))
            total = sum(grid.volume .* E)
            tail = 3n÷4+1:n
            outside = sum(grid.volume[tail] .* abs.(E[tail]))
            @test all(isfinite,E) && isfinite(lowest) && isfinite(P)
            # Pin the counterexample, so a finite but unphysical trial
            # cannot be mistaken for an acceptable replacement.
            if subtract
                @test lowest < 0 && P < 0
            else
                @test lowest >= 0 && P >= 0
            end
            return (;n,m,subtract,lowest,edge_power_c=P,outer_L1=outside/exact,
                    total_error=(total-exact)/exact)
        end
    end
end

@testset "Turn-on inside half a radius" begin
    for n in (8,16,32,64,128), m in (4,16), subtract in (false,true)
        row = switch_on(n,m,subtract)
        n==8 && m==4 && !subtract && println(join(keys(row),','))
        println(join(values(row),','))
    end
end
