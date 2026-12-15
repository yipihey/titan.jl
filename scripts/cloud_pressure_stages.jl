# Evaluate the saved stages with the original solver in a fresh process.
# Reconstruct each limiting case from its gas state. No replacement methods.
include("cloud_shell.jl")
include("replay_tables.jl")
using Titan.Trbdf2: _line_snapshot, combine_bdf2_old, C2, GAMMA
using TOML: parsefile

function pressure_response(w,cfg,halo,L,i,active)
    cfg.convection.fb_eps==0 || error("Expected unsmoothed turnover frequency")
    p=parcel(w,i,cfg,halo,L.ng,L.ns)
    omega=active ? p.ω : turnover_frequency(w,i,cfg,halo,p.d,p.d.p)
    th=active ? p.full : lresp(p.d,omega;include_rad=false)
    check=isobaric_response(p.d,omega;radiation=active)
    (;omega,th,check,p)
end

function pressure_face(w,cfg,bc,L,k,arm)
    halo=bc.ext_halo
    response(i)=pressure_response(w,cfg,halo,L,i,arm in ("control","ambient"))
    a,b=response(k),response(k+1)
    ambient=arm in ("ambient","both") ? w.pθ : w.Pambient_z
    left,right=ambient[k],ambient[k+1]
    f=face_response(w,k,a.th,b.th,cfg,halo,_tdc_par(cfg);ambient=(left,right))
    arm=="control" && f.flux!=w.F_conv[k+1] && error("Control face differs")
    area=face_area(w.rθ[k+1],true)
    tau=(w.dθ[k]+w.dθ[k+1])/2*((w.kap_z[k]+w.kap_z[k+1])/2)*f.ell
    row=(;face=k,T1=w.Tθ[k],T2=w.Tθ[k+1],w=w.wθ[k+1],left,right,
        dlnrho=log(w.dθ[k+1]/w.dθ[k]),dlnP=log(right/left),
        gamma=(a.th.gam1+b.th.gam1)/2,delta=f.delta,
        cp1=a.th.cp,cp2=b.th.cp,cp=f.cp,omega1=a.omega,omega2=b.omega,
        cp_err=max(abs(1-a.check.cp/a.th.cp),abs(1-b.check.cp/b.th.cp)),
        delta_err=max(abs(1-a.check.delta/a.th.del),abs(1-b.check.delta/b.th.del)),
        tau,sup=f.sup,loss=f.loss,ell=f.ell,acc=f.local_acc,power=area*f.flux)
    all(isfinite,values(row)) || error("Nonfinite response")
    row
end

function inspect_trials(lit,root,pin,base,out;prefix=Dict{String,Int}())
    _,cfg,bc=Experiment.restore(root)
    replay_tables(lit,cfg)
    arms=("control","response","ambient","both")
    all(a->a in arms && prefix[a]>0,keys(prefix)) || error("Invalid pressure probe prefix")
    for arm in arms
        data=parsefile(joinpath(base,arm,"probe.toml"))
        k,face=data["step"],data["face"]
        data["arm"]==arm && data["prefix_sha256"]==Experiment.digest(pin) || error("Wrong probe")
        verify_cloud_inputs(root,pin,k-1,k)
        dir=joinpath(base,arm,"trial")
        partial=haskey(prefix,arm)
        for bins in (partial ? [1] : data["bins"])
            before=archived_cloud_state(root,cfg,k-1)
            L=Experiment.check_layout(before,cfg)
            last=partial ? nothing : first(load_checkpoint(joinpath(dir,"bins-$bins.h5")))
            count=partial ? prefix[arm] : last.step-(k-1)
            for seq in 1:count
                stem=joinpath(dir,"bins-$bins-step-$seq")
                tr,t=load_checkpoint(stem*"-tr-only.h5")
                after,b=load_checkpoint(stem*"-end.h5")
                cfg==t==b && after.step==before.step+1 || error("Changed replay")
                old=build_old_stage(before,cfg)
                bdf=combine_bdf2_old(before,tr,cfg;bc,old_n=old)
                for (stage,st,prev,dt,theta) in ((:tr,tr,old,GAMMA*after.dt,0.5),(:end,after,bdf,C2*after.dt,1.0))
                    _line_snapshot(st,prev,cfg,bc,L,dt,theta,nothing)
                    w=_resid_ws(Float64,st.nz,L.ng,L.ns,st.nnuc)
                    row=pressure_face(w,cfg,bc,L,face,arm)
                    Experiment.append_row(out,(;arm,step=k,bins,seq,stage,row...))
                end
                before=after
            end
            partial || isequal(before,last) || error("End state mismatch")
        end
        verify_cloud_inputs(root,pin,k-1,k)
    end
end

function capacity_profile(out,st,w,cfg,bc,L)
    for zone in 1:st.nz
        (;omega,th,check,p)=pressure_response(w,cfg,bc.ext_halo,L,zone,false)
        frozen=lresp_frozen(p.d;include_rad=false)
        row=(;st.step,zone,T=st.T[zone],omega,omega_t=omega*st.time,
             full=p.full.cp,periodic=th.cp,direct=check.cp,frozen=frozen.cp,
             species=sum(check.species_cp),backward=check.backward)
        all(isfinite,values(row)) || error("Nonfinite capacity")
        Experiment.append_row(out,row)
    end
end

function inspect_fixed(lit,root,pin,out,steps;faces=nothing)
    _,cfg,bc=Experiment.restore(root)
    replay_tables(lit,cfg)
    verify_cloud_inputs(root,pin,steps)
    for step in steps
        st=archived_cloud_state(root,cfg,step)
        L=Experiment.check_layout(st,cfg)
        (;w)=cloud_snapshot(st,cfg,bc,L)
        if faces===:capacity
            capacity_profile(out,st,w,cfg,bc,L)
            continue
        end
        selected=isnothing(faces) ?
            (argmax(k->abs(face_area(st.r[k+1],true)*w.F_conv[k+1]),1:st.nz-1),) : faces
        for face in selected, arm in ("control","response","ambient","both")
            1 <= face < st.nz || error("Expected an interior face")
            row=pressure_face(w,cfg,bc,L,face,arm)
            Experiment.append_row(out,(;arm,step,row...))
        end
    end
    verify_cloud_inputs(root,pin,steps)
end

if abspath(PROGRAM_FILE)==(@__FILE__)
    if length(ARGS)>=6 && (first(ARGS) in ("--fixed","--capacity") || startswith(first(ARGS),"--faces="))
        ispath(ARGS[5]) && error("Choose a new file")
        faces=first(ARGS)=="--fixed" ? nothing : first(ARGS)=="--capacity" ? :capacity :
            parse.(Int,split(chopprefix(first(ARGS),"--faces="),','))
        inspect_fixed(ARGS[2:5]...,parse.(Int,ARGS[6:end]);faces)
    else
        prefix=Dict{String,Int}()
        if length(ARGS)==6 && startswith(first(ARGS),"--prefix=")
            arm,n=split(chopprefix(popfirst!(ARGS),"--prefix="),',')
            prefix[arm]=parse(Int,n)
        end
        length(ARGS)==5 || error("Expected TABLES RUN PIN REPLAY_ROOT NEW_CSV")
        ispath(ARGS[5]) && error("Choose a new file")
        inspect_trials(ARGS...;prefix)
    end
end
