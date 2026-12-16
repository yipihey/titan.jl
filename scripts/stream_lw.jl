# Read only native streaming endpoints. Evaluate the instantaneous group
# 3 flux equation with the same continuum tables and angular closure.
# Pass only fully tied interior faces to the explorer.
include("cloud_stream_frames.jl")
include("thin_flux.jl")

function stream_lw(lit,root,pin,schedule,series,out)
    verify_cloud_inputs(root,pin,0,23)
    base=stream_contract(root,pin,schedule,128,true)
    _,cfg,bc=Experiment.restore(root;exact_runtime=true)
    replay_tables(lit,cfg)
    @assert cfg.radiation.transient_ir
    @assert cfg.radiation.edges_ev[2:3]==[11.2,13.58993546844375]
    @assert cfg.radiation.flux_tie_lo==0.1
    mkdir(out)
    for (step,line) in enumerate(readlines(joinpath(series,"steps.csv"))[2:end])
        n,t,lo,dt=split(line,',')[1:4]
        packet=native_trial(series,step,base)
        st=packet.st
        @assert packet.cfg==cfg && st.step==step==parse(Int,n)
        @assert (st.time,st.time_lo,st.dt)==parse.(Float64,(t,lo,dt))
        # Retain evidence when the innermost face leaves the thin
        # regime. Its momentum row then needs the previous stage.
        function observe(group,face,tau,weight)
            @assert group==3
            face==2 || return
            Experiment.append_row(joinpath(out,"coverage.csv"),
                (;step,face,tau,weight,lo=cfg.radiation.flux_tie_lo,hi=cfg.radiation.flux_tie_hi))
        end
        faces=thin_faces(st,cfg,bc;groups=3:3,observe)
        Experiment.append_row(joinpath(out,"index.csv"),
            (;step,st.time,st.time_lo,st.nz,count=length(faces),packet.digest))
        for r in faces
            area=face_area(st.r[r.face],true)
            target=C_LIGHT*r.target-r.bath
            gap=C_LIGHT*r.defect
            Experiment.append_row(joinpath(out,"faces.csv"),
                (;step,r.face,r.tau,r.h,r.left,r.right,r.flux,r.bath,target,gap,area,r.relative))
        end
    end
    verify_cloud_inputs(root,pin,0,23)
end

length(ARGS)==6 || error("Expected TABLES RUN PIN SCHEDULE SERIES OUT")
stream_lw(ARGS...)
