# Compare initial EOS pressure forces on grids sharing every coarse face.
# No radiation, viscous or advective forces enter the gas-pressure column.
using Titan
using Titan.Constants: PC_CM, M_SUN, G_NEWTON
using Titan.Residuals: build_old_stage
using Titan.Gravity: halo_mass

function survey(io, nz)
    make(red_density) = Titan.ABN02.production(:eulerian; nz,cloud_msun=2e4,red_density)
    base,cfg,bc = make(false)
    trial,_,outer = make(true)
    base.r == trial.r || error("Unmatched grid")
    half_l1 = sum(abs,diff(trial.m)-diff(base.m))/(2*M_SUN)
    for (st,bc,method) in ((base,bc,"mass"),(trial,outer,"density"))
        old = build_old_stage(st,cfg)
        faces = 1:nz-1
        support = map(faces) do k
            r = st.r[k+1]
            g = G_NEWTON*(st.m[k+1]+halo_mass(bc.ext_halo,r))/r^2
            8π*r^2*(old.p_gas[k]-old.p_gas[k+1])/(old.dm[k]+old.dm[k+1])/g
        end
        k = argmin(support)
        rise(q) = maximum(q[2:end] ./ q[1:end-1]) - 1
        println(io,join((nz,method,st.m[end]/M_SUN,bc.rho_outer,st === base ? 0.0 : half_l1,
                         rise(st.rho),rise(old.p_gas),k,st.r[k+1]/PC_CM,support[k],maximum(support)),','))
    end
end

println("zones,profile,total_msun,edge_rho_g_cm3,moved_msun,max_density_rise,max_pressure_rise,least_support_face,r_pc,min_pressure_over_g,max_pressure_over_g")
for nz in (200,399,797,1593)
    survey(stdout,nz)
end
