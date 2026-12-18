# Reconstruct the signed compatible gravity term at saved endpoints.
# This leaves TR-BDF2 history terms out of the instantaneous power.
include("../scripts/cloud_jump.jl")

function powers(out,st,cfg,h,L)
    (;r,m,u,n,dm,flux) = face_inputs(st,cfg,h)
    R = zeros((n+1)*L.neqn)
    add_gravity_work!(R,L,r,m,u,dm,flux,h)
    carry = 0.
    for j in 2:n
        M = (dm[j-1]+dm[j])/2
        g = grav_accel(r[j],m[j]+halo_mass(h,r[j]),0.,0.,0.,:newtonian,true)
        jump = potential_jump(r,m,j,M,h)
        gap = flux[j]*jump-M*u[j]*g
        left = gap*(dm[j-1]/(dm[j-1]+dm[j]))
        @assert R[(j-2)*L.neqn+L.it]==carry+left
        carry = gap-left
        Experiment.append_row(out,(;step=st.step,face=j,r_cm=r[j],u=u[j],g,
            left_dm=dm[j-1],right_dm=dm[j],mdot=flux[j],jump,heat=-gap,
            shell_heat=-R[(j-2)*L.neqn+L.it]))
    end
    @assert R[(n-1)*L.neqn+L.it]==carry
end

function audit(root,out)
    ispath(out) && error("Choose a fresh directory")
    anchor = joinpath(root,"anchor")
    pin = joinpath(anchor,"pin","prefix.sha256")
    steps = 1628:1632
    last_state,cfg,bc = verified_replay_context(anchor,pin,steps)
    @assert cfg.hydro.gravity==:newtonian && cfg.hydro.compatible_gravity_work
    @assert cfg.mesh.mode==:eulerian && cfg.mesh.geometry==:spherical
    L = Experiment.check_layout(last_state,cfg)
    mkdir(out)
    for i in steps
        s = archived_cloud_state(anchor,cfg,i)
        @assert s.r==last_state.r
        powers(joinpath(out,"managed.csv"),s,cfg,bc.ext_halo,L)
    end
    for i in 1629:1630
        s,c = load_checkpoint(joinpath(root,"branch","trial-$i.h5"))
        @assert c==cfg && s.step==i && s.r==last_state.r
        i==1630 && @assert (s.time,s.time_lo)==(last_state.time,last_state.time_lo)
        powers(joinpath(out,"branch.csv"),s,cfg,bc.ext_halo,L)
    end
    verify_cloud_inputs(anchor,pin,steps)
end

audit(ARGS...)
