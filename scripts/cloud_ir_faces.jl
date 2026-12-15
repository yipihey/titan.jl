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
    if matching
        link = sink[:match]
        j = link.j
        edge==match_edge[] || error("Unexpected background pressure work")
        gap = j==1 ? 0. : (ray[j]+link.increment)-lab[j]
        Experiment.append_row(joinpath(face_out[],"link.csv"),
            (;id,step=st.step+1,dt,theta,ok,link...,gap))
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
        extra = matching && k==link.j ? link.increment : 0.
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
        Experiment.append_row(joinpath(face_out[],"faces.csv"),row)
    end
end

function run_faces(tables,root,pin,out,step,bins)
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

const matching = !isempty(ARGS) && first(ARGS)=="--match"
if matching
    popfirst!(ARGS)
    include("cloud_ir_match.jl")
    let (_,cfg,bc)=Experiment.restore(ARGS[2];exact_runtime=true)
        install_match(ARGS[2],cfg,bc)
    end
end
length(ARGS)>=6 || error("Expected [--match] TABLES RUN PIN OUTPUT STEP BINS...")
install_faces(ARGS[2])
Base.invokelatest(matching ? run_match : run_faces,ARGS[1:4]...,parse(Int,ARGS[5]),parse.(Int,ARGS[6:end]))
