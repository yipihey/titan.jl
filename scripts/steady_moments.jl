# Static radiation rows on a prescribed, regular sphere. Work in excess
# over the incident isotropic field B. x = E/B-1 and y = F/(cB).
using Titan.MeshMotion: zone_volume, face_area
using Titan.MultigroupRad: vefq
using Titan.Residuals: _outer_flux_over_c

function steady_moments(r,f,g,drag,source,absorb)
    n = length(f)
    length(r)==n+1 && length(drag)==n-1 && length(source)==length(absorb)==n ||
        throw(DimensionMismatch())
    first(r)==0 && all(>(0),diff(r)) && all(>(0),f) && g>0 || error("Invalid spherical closure")
    area = face_area.(r,true)
    volume = zone_volume.(r[1:n],r[2:end],true)
    q = [vefq(f[k],f[k+1],r[k],r[k+1],r[k+2],true) for k in 1:n-1]
    x,y = zeros(n),zeros(n+1)
    # Solve twice for the constant and linear parts of the outer
    # boundary defect. Each march satisfies energy and momentum on
    # every interior face. Only appropriate for transparent columns.
    function march(start)
        x[1] = start
        for k in 1:n
            y[k+1] = (area[k]*y[k]+volume[k]*(source[k]-absorb[k]*x[k]))/area[k+1]
            if k<n
                s = q[k]
                dp = (f[k]-f[k+1]) - (s-1)*(s+1)*f[k+1]
                x[k+1] = (f[k]*x[k]+dp-s*drag[k]*y[k+1])/(s*s*f[k+1])
            end
        end
        y[end]-g*x[end]-_outer_flux_over_c(g,1.,1.)
    end
    c = march(0.)
    slope = march(1.)-c
    isfinite(slope) && !iszero(slope) || error("Singular boundary response")
    residual = march(-c/slope)
    (;x,y,residual)
end
