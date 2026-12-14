# A steady solution on each discrete disk should stay stationary for
# arbitrary dt. Report the actual drift separately from integration error.
using Test
include("../scripts/cloud_ir_stationarity.jl")

function uniform_disk(n)
    geo = Rays.geometry(collect(0:n)./n)
    grid = geo.disk
    χ = ones(n)
    ref = steady_disk(grid,χ,χ)
    # Independent escaping energy on each projected annulus for unit
    # source and extinction. A complete chord has length twice the sum
    # of half-paths for this impact annulus.
    idx = 0
    p = 0.
    for j in 1:n
        length_j = sum(view(grid.length,idx+1:idx+n-j+1))
        p += grid.area[j]*(-expm1(-2length_j))
        idx += n-j+1
    end
    @test ref.power[end] ≈ p rtol=8n*eps()
    @test ref.defect < 8n*eps()
    if n==1
        @test ref.energy[1] ≈ 1+expm1(-4/3)/(4/3)
    end
    for h in (0.125,0.5,2.)
        state,out = frozen_step(geo,ref.history,χ,χ,h/C_LIGHT)
        @test all(isfinite,state)
        @test all(>=(0),view(state,:,1:2))
        drift = (out.power_c[end]-ref.power[end])/ref.power[end]
        gap = maximum(abs,out.energy-ref.energy)
        println(join((n,h,ref.power[end],ref.defect,drift,gap),','))
    end
end

@testset "Stationary angular reference" begin
    @test steady_segment(2.,0.,3.,4.) == (14.,8.)
    @test steady_segment(2.,3.,6.,4.) == (2.,2.)
    println("n,c_dt_over_R,stationary_power_c,shell_defect,relative_edge_flux_change,peak_energy_change")
    foreach(uniform_disk,(1,4,8,16,32,64,128))
end
