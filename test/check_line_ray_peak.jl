using Test
include("../scripts/line_ray_peak.jl")

@testset "Bounded search against every line, ray and bin" begin
    r = [0.,0.07,0.31,1.]
    T = [500.,325.,227.]
    # Include signed opacity, velocity shifts, thin spectra and chords
    # that omit the centre. Check both signs of velocity in every cell.
    opacity = [2. -2. 1.; -4. 7. 3.; 8. -30. -4.; 0. 0. 2.]
    for order in (1,2,4), scale in (1e2,1e5,1e6), speed in (0.,1e5,6e5)
        u = speed .* [0.,-.8,.5,-1.]
        rays = _rays(r,u,order)
        grid = _grid(T,u,2order)
        α = scale .* opacity
        result = ray_peak(α,rays,grid)
        reference = zeros(size(α,1),length(rays),length(grid.v))
        for (i,ray) in enumerate(rays), (j,v) in enumerate(grid.v), k in eachindex(T)
            for μ in (-1,1)
                x = (v+μ*ray.shift[k])/grid.widths[k]
                abs(x)>=6 && continue
                reference[:,i,j] .+= α[:,k].*(ray.path[k]*exp(-x^2)/(sqrt(π)*grid.widths[k]))
            end
        end
        j = only(findall(==(result.velocity_cm_s),grid.v))
        @test result.tau ≈ reference[result.line,result.ray,j] rtol=32eps()
        @test abs(result.tau) ≈ maximum(abs,reference) rtol=32eps()
        @test result.above_one==count(>=(1),maximum(reference;dims=(2,3)))
    end
end
