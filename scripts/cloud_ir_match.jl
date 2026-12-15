# Single-process numerical experiment for cloud_ir_faces.jl. Keep the
# incoming intensity unchanged. At the last moment-only face prescribe
# the NET lab power from the unknowns of the same Newton iteration.
include("cloud_window_steps.jl")
import Titan.TimeRays as Rays
using Titan.Residuals: value, vefq, _radiation_face_energy, _work_pressure
using Titan.Constants: C_LIGHT

const match_hi = Ref(NaN)
const match_edge = Ref(NaN)

function interface_index(w)
    depth(i) = value(w.dθ[i]*w.chi_m[1,i]*(w.rθ[i+1]-w.rθ[i]))
    n = length(w.dθ)
    for j in n:-1:2
        (depth(j-1)+depth(j))/2 >= match_hi[] && return j
    end
    1  # Transparent to the centre. No correction.
end

# Same lab power/c as ResidualAssembly on a fixed sphere where wt=0.
# The pressure uses the updated angular distribution to the right.
function inner_power(w,j,fr)
    r = w.rθ
    E = view(w.Eθ,1,:)
    fl = w.f_edd[1,j-1]
    qs = vefq(fl,fr,r[j-1],r[j],r[j+1],true)
    pressure = _work_pressure(fl*E[j-1]/qs,qs*fr*E[j],w.dmθ[j-1],w.dmθ[j],zero(fl),0.)
    adv = w.ur[j]*_radiation_face_energy(E,r,w.rcθ,w.ur[j],j,length(E))
    A = w.Aθ[j]
    (A*(w.Fθ[1,j]+w.uθ[j]*match_edge[])+A*adv+A*w.uθ[j]*pressure)/C_LIGHT
end

# An increment in incident intensity obeys the homogeneous transfer
# equation. The two coefficients propagate it to the exit and mean.
function attenuation(a,L)
    d = a*L
    exp(-d),-expm1(-d)/d
end

function illuminate!(w,stage,old,out,bath,h,chi,emit)
    j = interface_index(w)
    S = eltype(out.energy)
    n = length(chi)
    geo = stage.grid
    g = geo.disk
    exit = zeros(S,j-1)
    Rays.record_outgoing!(out,old,g,chi,emit,h,0.,j,exit)
    f = view(w.f_edd,1,:)
    Rays.factors!(f,geo,out,bath)
    j==1 && return (;j,increment=zero(S),gain=one(S),minimum=bath)
    # First exterior shell. For a fractional change of one in the
    # outward illumination, compute the response of J and K.
    hemisphere = dJ = dK = zero(S)
    for i in eachindex(exit)
        exit[i] += bath
        idx = (i-1)*n - (i-1)*(i-2)÷2 + j-i+1
        _,mean = attenuation(chi[j]+inv(h),g.length[idx])
        hemisphere += g.area[i]*exit[i]
        dJ += g.area[i]*g.length[idx]*mean*exit[i]
        dK += geo.weight[j,i]*mean*exit[i]
    end
    dJ /= g.volume[j]
    dK /= g.volume[j]
    J = bath+out.energy[j]
    K = J*f[j]
    # Scalar fixed point for pressure work (order u/c). In a frozen
    # band assembly the whole nonlocal field has primal values only.
    delta = zero(S)
    project(x) = S===Float64 ? value(x) : x
    for iter in 1:8
        fr = (K+delta*dK)/(J+delta*dJ)
        delta = (project(inner_power(w,j,fr))-out.power_c[j])/hemisphere
    end
    for i in eachindex(exit)
        change = delta*exit[i]
        for k in j:n
            idx = (i-1)*n - (i-1)*(i-2)÷2 + k-i+1
            t,mean = attenuation(chi[k]+inv(h),g.length[idx])
            increment = mean*change
            out.outward[idx],out.out_lo[idx] =
                Rays._store(out.outward[idx],out.out_lo[idx]+increment)
            shell = g.area[i]*g.length[idx]*increment/g.volume[k]
            out.energy[k] += shell
            out.change[k] += shell
            change *= t
            out.power_c[k+1] += g.area[i]*change
        end
    end
    Rays.factors!(f,geo,out,bath)
    (;j,increment=delta*hemisphere,gain=one(S)+delta,minimum=minimum(exit))
end

# Compile private copies from the verified run. Never modify the run's
# source or replace its input state. Leave the Newton products on the
# same path as the nonlinear residual, including the outward response.
function install_match(root,cfg,bc)
    cfg.radiation.transient_ir && cfg.mesh.mode==:eulerian && bc.rad_outer==:cmb ||
        error("Expected fixed sphere with CMB")
    match_hi[] = cfg.radiation.flux_tie_hi
    match_hi[]>cfg.radiation.flux_tie_lo>=0 || error("Need a flux transition")
    T = bc.T_rad_outer>=0 ? bc.T_rad_outer : cfg.radiation.t_cmb
    ng = cfg.radiation.ngroups
    b = Titan.MultigroupRad.planck_group_fracs!(zeros(ng),T,ng,cfg.radiation.edges_ev)
    db = Titan.MultigroupRad.planck_dB_group_fracs!(zeros(ng),T,ng,cfg.radiation.edges_ev)
    match_edge[] = (4/3)*Titan.Constants.A_RAD*T^4*db[1] - (4/3)*(Titan.Constants.A_RAD*T^4*b[1])
    file,body = source_function(root,"radiation/TimeRays.jl","advance!")
    signature = "function advance!(out::Field,old::Field,g::Disk,chi,emit,h,boundary;direct_c=nothing)"
    store = "out.power_c[k+1] += A*D"
    count(signature,body)==count(store,body)==1 || error("Unknown sweep")
    Base.include_string(Rays,replace(body,signature=>
        "function record_outgoing!(out::Field,old::Field,g::Disk,chi,emit,h,boundary,face,exit;direct_c=nothing)",
        store=>store*"\n            k+1==face && (exit[j]=I)"),file)

    file,body = source_function(root,"radiation/TimeRays.jl","split_streaming!")
    sig = "split_streaming!(field::Field,g::Disk,chi,h,lab_c,bath)"
    diff = "Δ(k+1)-Δ(k)"
    count(sig,body)==count(diff,body)==1 || error("Unknown streaming split")
    # At the matching face the INNER cell still needs to reconcile the
    # original sweep with the moment power. The OUTER cell has already
    # propagated the increment. Charge it only once.
    Base.include_string(Rays,replace(body,
        sig=>"matched_split!(field::Field,g::Disk,chi,h,lab_c,bath,link)",
        diff=>"Δ(k+1)-(Δ(k)+(k==link.j ? link.increment : 0.))"),file)

    file,body = source_function(root,"hydro/ResidualAssembly.jl","_ir_advance!")
    sweep = "TimeRays.advance!(out,old,grid,χ,emit,C_LIGHT*θ*dt,0.)\n    TimeRays.factors!(view(w.f_edd,1,:),stage.grid,out,bath)"
    save = "sink[:ir_trial] = trial"
    count(sweep,body)==count(save,body)==1 || error("Unknown residual assembly")
    Base.include_string(Titan.Residuals,replace(body,
        sweep=>"link = Main.illuminate!(w,stage,old,out,bath,C_LIGHT*θ*dt,χ,emit)",
        save=>save*"\n        sink[:match] = link"),file)
end

function run_match(tables,root,pin,out,step,bins)
    n = only(bins)
    n>=1 || error("Expected a positive subdivision count")
    verify_cloud_inputs(root,pin,step-1,step)
    _,cfg,bc = Experiment.restore(root;exact_runtime=true)
    s = archived_cloud_state(root,cfg,step-1)
    goal = archived_cloud_state(root,cfg,step)
    goals = [Titan.State.clock_after(_clock(s)...,goal.dt*(i/n)) for i in 1:n]
    last(goals)==_clock(goal) || error("Need a free interval")
    face_out[] = mkdir(out)
    observe = function(st,nk)
        Experiment.append_row(joinpath(out,"ends.csv"),(;step=st.step,last=stage_id[]))
        st.step-step<32 || error("Trial work budget reached")
    end
    advance_window(tables,root,out,s,cfg,bc,goals,i->false;observe,balanced=true)
    verify_cloud_inputs(root,pin,step-1,step)
end
