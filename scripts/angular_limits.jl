# Limiting solutions for the open spherical variable Eddington factors.
using Titan.BezierVEF: bezier_eddfac!
using ForwardDiff

function angular_limits(grid)
    first(grid)==0 && last(grid)==1 && all(>(0),diff(grid)) || error("Expected unit sphere")
    n = length(grid)-1
    function evaluate(τ)
        T = typeof(τ)
        f,h = zeros(T,n),zeros(T,n+1)
        g = bezier_eddfac!(f,h,T.(grid),fill(τ,n),fill(T(2),n);I_out=one(T))
        (;f,h,g.g_out)
    end
    # At zero extinction the derivative of the excess intensity
    # along a ray is just its upstream distance in the unit sphere.
    # The antisymmetric part is rμ, so dh/dτ = r/3. At the surface
    # the outgoing field is 1+2τμ to first order, hence dg/dτ = 1/6.
    derivative = ForwardDiff.derivative(τ->begin
        m = evaluate(τ)
        [m.h;m.g_out]
    end,0.)
    # At large depth even the shortest path from any centre attenuates
    # the bath by at least exp(-50), below Float64 relative precision.
    thick = evaluate(100/minimum(diff(grid)))
    (;n,f1=first(thick.f),max_f_error=maximum(abs,thick.f .- 1/3),
      first_flux_ratio=3derivative[2]/grid[2],
      max_h_error=maximum(abs,derivative[1:end-1] .- grid./3),
      surface_ratio=6last(derivative))
end

if abspath(PROGRAM_FILE)==(@__FILE__)
    println("n,f1,max_f_error,first_flux_ratio,max_h_error,surface_ratio")
    for n in (1,2,4,16,64,256)
        println(join(values(angular_limits(collect(0:n)./n)),','))
    end
end
