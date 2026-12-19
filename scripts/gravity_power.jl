using Titan.MeshMotion: zone_volume
using Titan.Gravity: grav_accel, halo_mass

# Isolate the change in gravitational potential energy from the Newtonian
# force term in the interior momentum rows. The fixed inflow face has no
# momentum equation. The difference includes open-boundary transport.
function gravity_power(a,b,bc,theta)
    mix(x,y) = (1-theta)*x + theta*y
    cell(s,k) = s.rho[k]*zone_volume(s.r[k],s.r[k+1],true)
    mass(k) = mix(cell(a,k),cell(b,k))
    power = 0.0
    for j in 2:b.nz
        r = mix(a.r[j],b.r[j])
        m = mix(a.m[j],b.m[j])
        bc.ext_halo === nothing || (m += halo_mass(bc.ext_halo,r))
        g = grav_accel(r,m,0.0,0.0,0.0,:newtonian,true)
        power -= 0.5*(mass(j-1)+mass(j))*mix(a.u[j],b.u[j])*g
    end
    power
end
