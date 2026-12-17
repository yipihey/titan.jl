# Offline only. Trace the *same* angular and moment evaluations used in
# the final line closure, before rollback destroys a failed trial.
abspath(PROGRAM_FILE)==(@__FILE__) || error("Use a fresh Julia process")
include("refine_cloud_step.jl")
include("verified_cloud.jl")
include("cloud_gas_rows.jl")
using Titan.Residuals: idx_E, idx_F, _ir_coefficients!
using Titan.MultigroupRad: flux_tie_weight

const face_out = Ref("")
const stage_id = Ref(0)

function install_faces(root)
    Threads.nthreads()==1 || error("Use one thread")
    file,body = source_function(root,"hydro/ResidualAssembly.jl","_ir_history!")
    line = "sink[:ir_power_c] = copy(out.power_c)"
    count(line,body)==1 || error("Unexpected angular closure")
    if matching
        split = "TimeRays.split_streaming!(out,stage.grid.disk,sink[:ir_chi],h,lab,sink[:ir_bath])"
        count(split,body)==1 || error("Unknown streaming interface")
        body = replace(body,split=>
            "TimeRays.matched_split!(out,stage.grid.disk,sink[:ir_chi],h,lab,sink[:ir_bath],sink[:match])")
    end
    Base.include_string(Titan.Residuals,replace(body,
        line=>line*"\n    sink[:ir_probe] = (lab,copy(adv),copy(work),edge,h)"),file)
    file,body = stage_source(root)
    line = "status = _finish_ir!(status,st,old,sink,L,dt,θ)"
    count(line,body)==1 || error("Unexpected stage")
    Base.include_string(Titan.Trbdf2,replace(body,
        line=>line*"\n            Main.face_probe(st,old,sink,L,cfg,bc,dt,θ,status.converged)"),file)
end

function face_probe(st,old,sink,L,cfg,bc,dt,theta,ok)
    w = _resid_ws(Float64,st.nz,L.ng,L.ns,st.nnuc)
    lab,adv,work,edge,h = sink[:ir_probe]
    ray = sink[:ir_power_c]
    bath = sink[:ir_bath]
    chi,emit = similar(st.rho),similar(st.rho)
    _ir_coefficients!(chi,emit,w,bc,bath,true)
    chi == sink[:ir_chi] && st.r == w.rθ || error("Stale stage workspace")
    disk = old.ir.grid.disk
    id = stage_id[] += 1
    if continuity
        # Record the final residual evaluation, before the working
        # arrays are reused. A stage need not belong to an accepted step.
        for k in 1:st.nz
            off=(k-1)*L.neqn
            Experiment.append_row(joinpath(face_out[],"continuity.csv"),
                (;id,step=st.step+1,k,dt,theta,r=st.r[k+1],V=disk.volume[k],
                  rho=st.rho[k],T=st.T[k],u=st.u[k+1],rc=w.rcθ[k],
                  d=w.dθ[k],velocity=w.ur[k+1],inner=w.dmdt[k],outer=w.dmdt[k+1],
                  mass=sink[:residual][off+L.id],thermal=sink[:residual][off+L.it]))
        end
    end
    if matching
        link = sink[:match]
        j = link.j
        edge==match_edge[] || error("Unexpected background pressure work")
        gap = j==1 ? 0. : (ray[j]+link.increment)-lab[j]
        Experiment.append_row(joinpath(face_out[],"link.csv"),
            (;id,step=st.step+1,dt,theta,ok,j,link.increment,link.gain,link.minimum,gap))
    end
    # Keep the unmodified, possibly extrapolated history for independent
    # transport checks. A stage history cannot be used as a restart.
    write(joinpath(face_out[],"old-$id.bin"),old.ir.old)
    depth(k) = w.dθ[k]*w.chi_m[1,k]*(st.r[k+1]-st.r[k])
    for k in 1:st.nz
        j = k+1
        r = st.r[j]
        V = disk.volume[k]
        J = bath + sink[:ir_excess][k]
        extra = matching ? link.increments[k] : 0.
        shift = ((ray[j]-lab[j])-(ray[k]-lab[k]+extra))/V/(chi[k]+inv(h))
        bad = isnothing(sink[:ir_shift])
        bad || shift == sink[:ir_shift][k] || error("Mismatched shift")
        tau = k<st.nz ? (depth(k)+depth(j))/2 : NaN
        wt = k<st.nz ? flux_tie_weight(tau,cfg.radiation.flux_tie_lo,cfg.radiation.flux_tie_hi) : NaN
        row = (;id,step=st.step+1,dt,theta,ok,bad,k,r,V,bath,h,chi=chi[k],emit=emit[k],
            tau,wt,J,shift,E=w.Eθ[1,k],end_E=st.E[1,k],f=w.f_edd[1,k],
            ray_c=ray[j],lab_c=lab[j],F=w.Fθ[1,j],adv=adv[j],work=work[j],
            edge_flux=edge*w.uθ[j],energy_row=sink[:residual][(k-1)*L.neqn+idx_E(L,1)],
            flux_row=sink[:residual][k*L.neqn+idx_F(L,1)])
        if matching && distributed_match[]
            row = (;row...,increment=extra,gain=link.gains[k],minimum=link.minima[k])
        end
        Experiment.append_row(joinpath(face_out[],"faces.csv"),row)
    end
end

function run_faces(tables,root,pin,out,step,bins;start=nothing)
    if start!==nothing
        bins==[1] && 0<=start<step || error("Native history requires a contiguous control window")
        verify_cloud_inputs(root,pin,start,step)
        _,cfg,bc = Experiment.restore(root;exact_runtime=true)
        s = archived_cloud_state(root,cfg,start)
        goals = [_clock(archived_cloud_state(root,cfg,k)) for k in start+1:step]
        face_out[] = mkdir(out)
        record = (st,nk)->Experiment.append_row(joinpath(out,"ends.csv"),(;step=st.step,last=stage_id[]))
        advance_window(tables,root,out,s,cfg,bc,goals,i->true;observe=record,allow_be=true)
        verify_cloud_inputs(root,pin,start,step)
        return
    end
    verify_cloud_inputs(root,pin,step-1,step)
    face_out[] = out
    # Mark exactly which stage records belong to each accepted substep.
    observe = function(before,stage,st,cfg,bc,L,info,ledger)
        Experiment.append_row(joinpath(out,"ends.csv"),
            (;info.bins,info.bin,step=st.step,last=stage_id[]))
    end
    refine_cloud_step(replay_tables(tables,root),root,out,step,bins;observe,radiation=true)
    verify_cloud_inputs(root,pin,step-1,step)
end

const continuity = !isempty(ARGS) && first(ARGS)=="--continuity"
continuity && popfirst!(ARGS)
const matching = !isempty(ARGS) && first(ARGS) in ("--match","--distributed")
const be_control = !isempty(ARGS) && first(ARGS)=="--be-control"
if matching || be_control
    method = popfirst!(ARGS)
    include("cloud_ir_match.jl")
    distributed_match[] = method=="--distributed"
    if distributed_match[] && !isempty(ARGS) && startswith(first(ARGS),"--history=")
        profile_match[] = Symbol(split(popfirst!(ARGS),'=';limit=2)[2])
        profile_match[] in (:shape,:fit) || error("Expected shape or fit")
    end
end
opts = !be_control && !isempty(ARGS) && startswith(first(ARGS),"--start=") ?
    (;start=parse(Int,split(popfirst!(ARGS),'=';limit=2)[2])) : (;)
if !matching && haskey(opts,:start)
    include("cloud_window_steps.jl")
end
if matching && !isempty(ARGS) && startswith(first(ARGS),"--schedule=")
    opts = (;opts...,schedule=split(popfirst!(ARGS),'=';limit=2)[2])
end
if matching && !isempty(ARGS) && startswith(first(ARGS),r"^--(refine-trial|proposal|restart-crossing)=")
    option,parent=split(popfirst!(ARGS),'=';limit=2)
    opts = (;opts...,parent,proposal=option=="--proposal",crossing=option=="--restart-crossing")
end
length(ARGS)>=6 || error("Expected [--continuity] [--match | --distributed [--history=shape|fit] | --be-control] [--start=N] [--schedule=CSV | --refine-trial=DIR | --proposal=DIR | --restart-crossing=DIR] TABLES RUN PIN OUTPUT STEP BINS...")
if matching
    let (_,cfg,bc)=Experiment.restore(ARGS[2];exact_runtime=true)
        install_match(ARGS[2],cfg,bc)
    end
elseif be_control
    # Exercise the original BE path at the same durations as a fallback
    # window, without changing config, clock, physical state or transport.
    let (file,body)=source_function(ARGS[2],"solver/Trbdf2.jl","advance_step!")
        line = "use_be = (cfg.solver.integrator == :be) || (st.ctrl.be_fallback_left > 0)"
        count(line,body)==1 || error("Unknown BE selector")
        Base.include_string(Titan.Trbdf2,replace(body,line=>"use_be = true"),file)
    end
end
install_faces(ARGS[2])
Base.invokelatest(matching || be_control ? run_match : run_faces,ARGS[1:4]...,parse(Int,ARGS[5]),parse.(Int,ARGS[6:end]);opts...)
