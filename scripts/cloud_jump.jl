# Replay only the compatible gravity correction. Use the saved enclosed
# masses as the momentum and gas rows do, even at finite Newton tolerance.
include("experiment.jl")
using Printf: @sprintf
include("verified_cloud.jl")
using Titan
using Titan.Constants: G_NEWTON
using Titan.Gravity: potential_jump, add_gravity_work!, grav_accel
using Titan.MeshMotion: zone_volume, face_area, vanleer_face

function measure_jump(st,cfg,h,L,out)
    r,m,u,d = st.r,st.m,st.u,st.rho
    n = st.nz
    # The zero-radius node has no gas self potential even if the
    # enclosed-mass solve leaves a residual in the first row.
    r[1]==0 && cfg.mesh.inner_mass==0 && r[7] <= h.r_tab[1] || error("Expected a regular halo core")
    dm = [d[k]*zone_volume(r[k],r[k+1],true) for k in 1:n]
    rc = [(r[k]+r[k+1])/2 for k in 1:n]
    flux = zeros(n+1)
    for j in 2:n
        flux[j] = face_area(r[j],true)*u[j]*vanleer_face(d,r,rc,u[j],j,n)
    end
    R = zeros((n+1)*L.neqn)
    add_gravity_work!(R,L,r,m,u,dm,flux,h)
    left = 0.
    for j in 2:6
        M = (dm[j-1]+dm[j])/2
        g = grav_accel(r[j],m[j]+halo_mass(h,r[j]),0.,0.,0.,cfg.hydro.gravity,true)
        jump = potential_jump(r,m,j,M,h)
        # Use the absolute halo potentials at 256 bits. No core
        # simplification or subtraction of the halo zero point here.
        ref = setprecision(256) do
            phi(i) = halo_potential(h,BigFloat(r[i])) -
                (i==1 ? BigFloat(0) : BigFloat(G_NEWTON)*m[i]/r[i])
            Float64((phi(j+1)-phi(j-1))/2+BigFloat(G_NEWTON)*M/r[j])
        end
        adv = flux[j]*jump
        work = M*u[j]*g
        gap = adv-work
        part = gap*(dm[j-1]/(dm[j-1]+dm[j]))
        R[(j-2)*L.neqn+L.it] == left+part || error("Gravity assembly mismatch")
        left = gap-part
        row = (;step=st.step,zone=j-1,inner_mass=m[1],jump,ref,mdot=flux[j],work,adv,gap,
               heat=-gap/(2*M),bias=-flux[j]*(jump-ref)/(2*M))
        all(isfinite,values(row)) || error("Invalid gravitational work")
        Experiment.append_row(out,row)
    end
end

function jump_history(root,manifest,out)
    ispath(out) && error("Choose a fresh output file")
    latest,cfg,bc = Experiment.restore(root)
    cfg.mesh.mode===:eulerian && cfg.hydro.compatible_gravity_work &&
        cfg.hydro.gravity===:newtonian && latest.step>=377 || error("Expected the pilot")
    L = Experiment.check_layout(latest,cfg)
    verify_cloud_inputs(root,manifest,310,377)
    for i in 310:377
        st,c = load_checkpoint(joinpath(root,@sprintf("ck/ck_%09d.h5",i)))
        st.step==i && c==cfg && st.r==latest.r || error("Mismatched checkpoint")
        measure_jump(st,cfg,bc.ext_halo,L,out)
    end
end

if abspath(PROGRAM_FILE)==(@__FILE__)
    jump_history(ARGS...)
end
