# Signed heat transport into a specified shell of a refinement replay.
# Rebuild explorer frames to check the gas endpoint and H2 exchange.
include("cloud_parcel_limits.jl")
using Titan.Trbdf2: H2Coupling
using Titan.ExplorerFrame: explorer_frame

# Apply 54c5d2d to each side separately. Averaging gamma before
# applying the nonlinear map could conceal a low value on one side.
function replay_floor(s,cfg,halo,w,L,k)
    th = [parcel(w,i,cfg,halo,L.ng,L.ns).full for i in 1:s.nz]
    trial = trial_response.(th)
    par = _tdc_par(cfg)
    function at(i)
        v = face_response(w,i,trial[i],trial[i+1],cfg,halo,par)
        f = w.F_conv[i+1]
        isfinite(v.flux) && isfinite(v.sup) || error("Invalid adjusted parcel at face $i")
        (;flux=v.flux,change=abs(v.flux-f),active=f!=0,
          flux_change=sign(v.flux)!=sign(f),drive_change=sign(v.sup)!=sign(w.sup_if[i+1]))
    end
    faces = map(at,1:s.nz-1)
    peak,idx = findmax(v->v.change,faces)
    (;step=s.step,minimum_gamma=minimum(x->x.gam1,th),below=count(x->x.gam1<0.8,th),
      gamma_inner=th[k-1].gam1,gamma_shell=th[k].gam1,gamma_outer=th[k+1].gam1,
      active=count(x->x.active,faces),drive_changes=count(x->x.drive_change,faces),
      flux_changes=count(x->x.flux_change,faces),peak,peak_face=idx,
      inner=faces[k-1].flux,outer=faces[k].flux)
end

function replay_cold(tables,root,pin,trial,manifest,out,first,last,k)
    verify_cloud_inputs(root,pin,[first-1])
    initial,cfg,bc = Experiment.restore(root)
    lines = H2Coupling(replay_tables(tables,cfg),initial.nz)
    L = Experiment.check_layout(initial,cfg)
    hashes = Dict(file => sha for (sha,file) in split.(readlines(manifest)))
    mkdir(out)
    for step in first:last
        file = "trial-$step.h5"
        path = joinpath(trial,file)
        Experiment.digest(path)==hashes[file] || error("Changed replay checkpoint")
        s,c = load_checkpoint(path)
        c==cfg && s.step==step && s.r==initial.r && 1<k<s.nz || error("Wrong grid or history")
        (;old,w,power) = gas_endpoint(s,cfg,bc,L,k)
        Experiment.append_row(joinpath(out,"floor.csv"),replay_floor(s,cfg,bc.ext_halo,w,L,k))
        dm = old.dm[k]
        A = face_area.(s.r,true)
        conv = (A[k]*w.F_conv[k]-A[k+1]*w.F_conv[k+1])/dm
        base = power[k]/dm
        row = (;step,time_s=s.time,time_lo_s=s.time_lo,dt_s=s.dt,zone=k,mass_g=dm,
               inner_K=s.T[k-1],T_K=s.T[k],outer_K=s.T[k+1],conv,other_before_lines=base-conv)
        all(isfinite,values(row)) || error("Invalid energy terms")
        Experiment.append_row(joinpath(out,"shell.csv"),row)
        for i in k-1:k
            x,y = [parcel(w,j,cfg,bc.ext_halo,L.ng,L.ns) for j in i:i+1]
            par = _tdc_par(cfg)
            function face(a,b;ambient=nothing)
                face_response(w,i,a,b,cfg,bc.ext_halo,par;ambient)
            end
            actual = face(x.full,y.full)
            actual.flux==w.F_conv[i+1] || error("Inconsistent face flux")
            material = face(x.full,y.full;ambient=(w.pθ[i],w.pθ[i+1]))
            frozen = face(lresp_frozen(x.d),lresp_frozen(y.d))
            gas = face(lresp_frozen(x.d;include_rad=false),lresp_frozen(y.d;include_rad=false))
            tau = actual.ell*(s.rho[i]+s.rho[i+1])*(w.kap_z[i]+w.kap_z[i+1])/4
            result = (;step,face=i,r_cm=s.r[i+1],speed=s.w[i+1],tau,cp=actual.cp,
                       gamma=(x.full.gam1+y.full.gam1)/2,flux=actual.flux,
                       material=material.flux,frozen=frozen.flux,gas_frozen=gas.flux)
            all(isfinite,values(result)) || error("Invalid face response")
            Experiment.append_row(joinpath(out,"faces.csv"),result)
        end
        # Run last because the explorer reuses the residual workspace.
        sink = Dict{Symbol,Any}()
        frame = explorer_frame(s,cfg;bc,L,lines,sink)
        lines.ws.pops==s.h2_pops || error("Different H2 populations")
        field(name) = only(v for (key,_,v) in frame.fields if key==name)
        heat = -sink[:h2_loss][k]/s.rho[k]
        Float32(field("cv_heat")[k])==Float32(conv) &&
            Float32(field("h2_line_net")[k])==Float32(sink[:h2_loss][k]) ||
            error("Explorer disagrees with endpoint")
        h2 = (;step,zone=k,rho=s.rho[k],line_heat=heat,net_heat=base+heat,
                divergence_heat=-diff(lines.ws.luminosity)[k]/dm)
        all(isfinite,values(h2)) || error("Invalid line replay")
        Experiment.append_row(joinpath(out,"lines.csv"),h2)
    end
end

if abspath(PROGRAM_FILE)==(@__FILE__)
    replay_cold(ARGS[1:6]...,parse.(Int,ARGS[7:9])...)
end
