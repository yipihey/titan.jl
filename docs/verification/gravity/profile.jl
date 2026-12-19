# Compare the stellar profile response with the initial power of the correction.
include(joinpath(@__DIR__,"../../../scripts/refine.jl"))
using Titan.MeshMotion: vanleer_face,face_area
using Titan.Gravity: add_gravity_work!
using Titan.Constants: R_SUN
using Titan.StellarDiagnostics: sound_speed

function profile(original,corrected,out)
    ispath(out) && error("Use a new output path")
    a,b = (Experiment.restore(joinpath(root,"steps_4")) for root in (original,corrected))
    @assert a.st.time==b.st.time && b.cfg.hydro.compatible_gravity_work && !a.cfg.hydro.compatible_gravity_work
    (;st,cfg,bc) = Experiment.reference("massive",-1.0)
    L = EqLayout(cfg)
    n = st.nz
    r = st.r
    centers = (r[2:end].+r[1:end-1])./2
    dm = [st.rho[k]*zone_volume(r[k],r[k+1],true) for k in 1:n]
    flux = zeros(n+1)
    for j in 2:n
        flux[j] = face_area(r[j],true)*st.u[j]*vanleer_face(st.rho,r,centers,st.u[j],j,n)
    end
    residual = zeros(L.neqn*(n+1))
    add_gravity_work!(residual,L,r,st.m,st.u,dm,flux,bc.ext_halo)
    for k in 1:n
        power = -residual[(k-1)*L.neqn+L.it]/dm[k]
        cs = sound_speed(st,cfg,k)
        Experiment.append_row(out,(;zone=k,r_rsun=centers[k]/R_SUN,rho_initial=st.rho[k],
            T_initial=st.T[k],u_outer_initial=st.u[k+1],sound_speed=cs,power_erg_g_s=power,
            T_original=a.st.T[k],T_corrected=b.st.T[k],delta_T_fraction=b.st.T[k]/a.st.T[k]-1,
            delta_rho_fraction=b.st.rho[k]/a.st.rho[k]-1,delta_u_outer=b.st.u[k+1]-a.st.u[k+1]))
    end
end
profile(ARGS...)
