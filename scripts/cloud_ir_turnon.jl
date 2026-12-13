# Uniform thermal source switched on in an isotropic incident bath.
# Set radius, light speed and initial energy to one. The source intensity
# is twice the incident intensity. Before a characteristic can arrive
# from the boundary, every ray has the same excess 1-exp(-τt).
include("cloud_time_rays.jl")
using Titan.BezierVEF: bezier_eddfac!
using Titan.Residuals: _thin_flux_over_c

function turnon(n,steps,τ)
    n>=2 && steps>=2 && iseven(steps) && τ>0 || throw(ArgumentError("Invalid turn-on problem"))
    r = collect(0:n)./n
    χ = fill(τ,n)
    f,h = zeros(n),zeros(n+1)
    bezier_eddfac!(f,h,r,χ,fill(2.,n);I_out=1.)
    # The stationary thin constraint is applied to the initially uniform
    # bath. The first shell has area/volume = 3/r and no inner flux.
    div = 3*_thin_flux_over_c(h[2],1.,1.)/r[2]
    initial_rate_ratio = (τ-div)/τ

    grid = CloudTimeRays.disk(r)
    a = CloudTimeRays.isotropic(grid,zeros(n))
    b = deepcopy(a)
    # Subtract the bath from both the initial intensity and source.
    dt = 1/steps
    for _ in 1:steps÷2
        CloudTimeRays.advance!(b,a,grid,χ,χ,dt,0.)
        a,b = b,a
    end
    exact = -expm1(-τ/2)
    return (; n,steps,τ,initial_rate_ratio,exact,transient=a.energy[1],
              relative_error=(a.energy[1]-exact)/exact)
end

if abspath(PROGRAM_FILE)==(@__FILE__)
    for n in (8,16,32,64,128)
        row = turnon(n,4n,1e-7)
        n==8 && println(join(keys(row),","))
        println(join(values(row),","))
    end
end
