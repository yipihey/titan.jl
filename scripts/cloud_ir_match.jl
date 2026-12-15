# Single-process numerical experiment for cloud_ir_faces.jl. Keep the
# incoming intensity unchanged. Couple outgoing rays to the NET lab
# power of the same Newton iteration at one face or across the grid.
include("cloud_window_steps.jl")
import Titan.TimeRays as Rays
using Titan.Residuals: value, vefq, _radiation_face_energy, _work_pressure, _thin_work_pressure
using Titan.MultigroupRad: flux_tie_weight
using Titan.Constants: C_LIGHT
include("ir_profile.jl")

const profile_match = Ref(:constant)
const match_hi = Ref(NaN)
const match_lo = Ref(NaN)
const distributed_match = Ref(false)
const match_edge = Ref(NaN)

function interface_index(w)
    depth(i) = value(w.dθ[i]*w.chi_m[1,i]*(w.rθ[i+1]-w.rθ[i]))
    n = length(w.dθ)
    for j in n:-1:2
        (depth(j-1)+depth(j))/2 >= match_hi[] && return j
    end
    1  # Transparent to the centre. No correction.
end

# Same lab power/c as ResidualAssembly on a fixed sphere.
# The pressure uses the updated angular distribution to the right.
function inner_power(w,j,fr,wt=0.)
    r = w.rθ
    E = view(w.Eθ,1,:)
    fl = w.f_edd[1,j-1]
    qs = vefq(fl,fr,r[j-1],r[j],r[j+1],true)
    Ew = _radiation_face_energy(E,r,w.rcθ,w.uθ[j],j,length(E))
    thin = _thin_work_pressure(fl,fr,w.rcθ[j-1],r[j],w.rcθ[j],Ew)
    pressure = _work_pressure(fl*E[j-1]/qs,qs*fr*E[j],w.dmθ[j-1],w.dmθ[j],thin,wt)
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

function illuminate!(w,stage,old,out,bath,h,chi,emit;distributed=distributed_match[])
    S = eltype(out.energy)
    n = length(chi)
    geo = stage.grid
    g = geo.disk
    exits = similar(out.outward)
    if profile_match[]==:constant
        Rays.record_outgoing!(out,old,g,chi,emit,h,0.,exits)
    else
        # Recover the old angular profile from history, independent
        # of the current incident beam. Its homogeneous response is
        # therefore the same exponential for either reconstruction.
        fit = profile_match[]==:fit ? inferred_emission : nothing
        shaped_sweep!(out,old,g,chi,emit,h,0.,bath,fit;exits)
    end
    f = view(w.f_edd,1,:)
    Rays.factors!(f,geo,out,bath)
    # In distributed mode this index is used for reporting only.
    j = interface_index(w)
    change = zeros(S,n)
    increments = zeros(S,n)
    gain = ones(S,n)
    floor = fill(S(bath),n)
    project(x) = S===Float64 ? value(x) : x
    depth(k) = w.dθ[k]*w.chi_m[1,k]*(w.rθ[k+1]-w.rθ[k])
    for k in 2:n
        !distributed && (j==1 || k<j) && continue
        wt = flux_tie_weight((depth(k-1)+depth(k))/2,match_lo[],match_hi[])
        weight = distributed ? project(1-wt) : S(k==j)
        # Affine response to one fractional increase of the outward
        # hemisphere. The previous shell already changed the incident
        # beam by change[i], which contributes to both moments.
        hemisphere = dJ = dK = oldJ = oldK = zero(S)
        for i in 1:k-1
            idx = (i-1)*n - (i-1)*(i-2)÷2 + k-i+1
            _,mean = attenuation(chi[k]+inv(h),g.length[idx])
            I = bath+exits[idx-1]+change[i]
            floor[k] = i==1 ? I : min(floor[k],I)
            hemisphere += g.area[i]*I
            wJ = g.area[i]*g.length[idx]*mean
            wK = geo.weight[k,i]*mean
            oldJ += wJ*change[i]
            oldK += wK*change[i]
            dJ += wJ*I
            dK += wK*I
        end
        V = g.volume[k]
        dJ /= V
        dK /= V
        J = bath+out.energy[k]
        K = J*f[k]+oldK/V
        J += oldJ/V
        # The pressure work is order u/c. Iterate its scalar feedback
        # through f=K/J. Check the remaining gap at every traced exit.
        delta = zero(S)
        if !iszero(value(weight))
            for iter in 1:8
                fr = (K+delta*dK)/(J+delta*dJ)
                delta = weight*(project(inner_power(w,k,fr,wt))-out.power_c[k])/hemisphere
            end
        end
        increments[k] = delta*hemisphere
        gain[k] += delta
        for i in 1:k-1
            idx = (i-1)*n - (i-1)*(i-2)÷2 + k-i+1
            t,mean = attenuation(chi[k]+inv(h),g.length[idx])
            change[i] += delta*(bath+exits[idx-1]+change[i])
            increment = mean*change[i]
            out.outward[idx],out.out_lo[idx] =
                Rays._store(out.outward[idx],out.out_lo[idx]+increment)
            shell = g.area[i]*g.length[idx]*increment/V
            out.energy[k] += shell
            out.change[k] += shell
            change[i] *= t
            out.power_c[k+1] += g.area[i]*change[i]
        end
        pressure = Rays.pressure_integral(g,out,geo.weight,k)/V
        f[k] = (bath/3+pressure)/(bath+out.energy[k])
    end
    (;j,increment=increments[j],gain=gain[j],minimum=floor[j],increments,gains=gain,minima=floor)
end

# Compile private copies from the verified run. Never modify the run's
# source or replace its input state. Leave the Newton products on the
# same path as the nonlinear residual, including the outward response.
function install_match(root,cfg,bc)
    cfg.radiation.transient_ir && cfg.mesh.mode==:eulerian && bc.rad_outer==:cmb ||
        error("Expected fixed sphere with CMB")
    match_hi[] = cfg.radiation.flux_tie_hi
    match_lo[] = cfg.radiation.flux_tie_lo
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
        "function record_outgoing!(out::Field,old::Field,g::Disk,chi,emit,h,boundary,exit;direct_c=nothing)",
        store=>store*"\n            exit[idx]=I"),file)

    file,body = source_function(root,"radiation/TimeRays.jl","split_streaming!")
    sig = "split_streaming!(field::Field,g::Disk,chi,h,lab_c,bath)"
    diff = "Δ(k+1)-Δ(k)"
    count(sig,body)==count(diff,body)==1 || error("Unknown streaming split")
    # At the matching face the INNER cell still needs to reconcile the
    # original sweep with the moment power. The OUTER cell has already
    # propagated the increment. Charge it only once.
    Base.include_string(Rays,replace(body,
        sig=>"matched_split!(field::Field,g::Disk,chi,h,lab_c,bath,link)",
        diff=>"Δ(k+1)-(Δ(k)+link.increments[k])"),file)

    file,body = source_function(root,"hydro/ResidualAssembly.jl","_ir_advance!")
    sweep = "TimeRays.advance!(out,old,grid,χ,emit,C_LIGHT*θ*dt,0.)\n    TimeRays.factors!(view(w.f_edd,1,:),stage.grid,out,bath)"
    save = "sink[:ir_trial] = trial"
    count(sweep,body)==count(save,body)==1 || error("Unknown residual assembly")
    Base.include_string(Titan.Residuals,replace(body,
        sweep=>"link = Main.illuminate!(w,stage,old,out,bath,C_LIGHT*θ*dt,χ,emit)",
        save=>save*"\n        sink[:match] = link"),file)
end

# A parent trial can have different numbering and state from the
# archive. Only its final time must match the archived comparison time.
function refine_trial(tables,root,pin,out,step,bins,start,parent;proposal=false,crossing=false)
    distributed_match[] && first(bins)==1 && issorted(bins) && allunique(bins) &&
        all(ispow2,bins) || error("Expected distributed control followed by binary subdivisions")
    verify_cloud_inputs(root,pin,[0,step])
    _,cfg,bc = Experiment.restore(root;exact_runtime=true)
    files = [joinpath(parent,"trial-$i.h5") for i in start:(proposal ? start : start+1)]
    hashes = Experiment.digest.(files)
    s,a = load_checkpoint(first(files))
    a==cfg && s.step==start || error("Wrong parent state")
    archive=_clock(archived_cloud_state(root,cfg,step))
    if proposal
        # The clock of the archived failure is a crossing to verify.
        # Use the parent's unchanged next proposal as the full interval.
        duration=s.dt_next
        target=Titan.State.clock_after(_clock(s)...,duration)
        _clock(s)<archive<target || error("Proposal does not span the requested clock")
    else
        goal,b = load_checkpoint(last(files))
        duration,target=goal.dt,_clock(goal)
        if crossing
            bins==[1] && _clock(s)<archive<target || error("Need a single archived clock crossing")
        else
            target==archive || error("Parent and archive do not end at the same clock")
        end
        b==cfg && goal.step==start+1 &&
            Titan.State.clock_after(_clock(s)...,duration)==target ||
            error("Parent trajectory does not match requested interval")
    end
    mkdir(out)
    for n in bins
        st = copy(s)
        times = typeof(_clock(s))[]
        t = _clock(s)
        for _ in 1:n
            t = Titan.State.clock_after(t...,duration/n)
            push!(times,t)
        end
        t==target || error("Inexact subdivision")
        dir = mkdir(joinpath(out,"bins-$n"))
        face_out[] = dir
        stage_id[] = 0
        observe = function(state,nk)
            Experiment.append_row(joinpath(dir,"ends.csv"),(;step=state.step,last=stage_id[]))
            state.step-start<=n || error("Extra steps in fixed-duration comparison")
        end
        advance_window(tables,root,dir,st,cfg,bc,times,i->false;observe)
        st.step==start+n && st.dt==duration/n || error("Unexpected subdivision")
        !proposal && n==1 && !isequal(st,goal) && error("Cold restart changed the parent state")
    end
    hashes==Experiment.digest.(files) || error("Parent checkpoints changed during replay")
    verify_cloud_inputs(root,pin,[0,step])
end

function run_match(tables,root,pin,out,step,bins;start=step-1,schedule=nothing,parent=nothing,proposal=false,crossing=false)
    if !isnothing(parent)
        isnothing(schedule) || error("Use either a schedule or a parent trajectory")
        return refine_trial(tables,root,pin,out,step,bins,start,parent;proposal,crossing)
    end
    if length(bins)>1
        # Compile once, then reload the starting checkpoint and allocate
        # fresh solver and line workspaces for each schedule.
        !isnothing(schedule) && !be_control && issorted(bins) &&
            allunique(bins) && all(in((1,2,4)),bins) || error("Need ordered schedule subdivisions")
        mkdir(out)
        for n in bins
            stage_id[] = 0
            run_match(tables,root,pin,joinpath(out,"bins-$n"),step,[n];start,schedule)
        end
        return
    end
    n = only(bins)
    0<=start<step && n>=1 || error("Expected a valid interval and positive subdivision count")
    verify_cloud_inputs(root,pin,start,step)
    _,cfg,bc = Experiment.restore(root;exact_runtime=true)
    s = archived_cloud_state(root,cfg,start)
    goal = archived_cloud_state(root,cfg,step)
    goals = if be_control
        start==step-1 && n>1 || error("BE control requires subdivisions of one interval")
        [_clock(goal)]
    elseif !isnothing(schedule)
        # Only the durations and the two-part clocks are shared. Solve
        # every stage afresh, including the first refined interval.
        accepted_clocks(schedule,s,[_clock(goal)],1;subdivide=n,warmup=false)
    elseif start==step-1
        points = [Titan.State.clock_after(_clock(s)...,goal.dt*(i/n)) for i in 1:n]
        last(points)==_clock(goal) || error("Need a free interval")
        points
    else
        n==1 || error("Use one final clock for the adaptive window")
        [_clock(goal)]
    end
    face_out[] = mkdir(out)
    observe = function(st,nk)
        Experiment.append_row(joinpath(out,"ends.csv"),(;step=st.step,last=stage_id[]))
        st.step-start<=max(32,4*(step-start)) || error("Trial work budget reached")
    end
    # A changed radiation field can undershoot when extrapolated from
    # the inherited history. Record the native BE fallback and its
    # energy ledger. Only the separate control forces BE.
    caps = be_control ? (;initial_cap=goal.dt/n,next_cap=(a,b,c,d)->goal.dt/n) : (;balanced=true)
    advance_window(tables,root,out,s,cfg,bc,goals,i->false;observe,allow_be=true,caps...)
    verify_cloud_inputs(root,pin,start,step)
end
