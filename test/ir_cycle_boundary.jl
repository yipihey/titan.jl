# Rebuild the actual stage sweeps on the archived coupled paths. Trace
# outgoing intensities at the transition and at the first fully tied face.
include("ir_schedule.jl")

function boundaries(io,beams,mode,state,old,cfg,bc,L,dt,point)
    step = state.step + (point==:tr)
    θ = point==:tr ? 0.5 : 1.
    duration = (point==:tr ? GAMMA : C2)*dt
    h = C_LIGHT*θ*duration
    sink = _line_snapshot(state,old,cfg,bc,L,duration,θ,nothing)
    w = _resid_ws(Float64,state.nz,L.ng,L.ns,state.nnuc)
    n = state.nz
    χ,q = similar(state.rho),similar(state.rho)
    bath = sink[:ir_bath]
    _ir_coefficients!(χ,q,w,bc,bath,true)
    @assert χ==sink[:ir_chi] && state.r==w.rθ && sink[:ir_match].valid
    terminal = similar(state.ir_history)
    Rays.endpoint!(terminal,old.ir,sink[:ir_trial],θ)
    @assert terminal==state.ir_history
    disk = old.ir.grid.disk
    source = Rays.field(disk,old.ir.old)
    dest = Rays.field(disk,similar(terminal))
    exits = similar(dest.outward)
    profile_bath = cfg.radiation.reconstruct_ir ? bath : nothing
    Rays.advance!(dest,source,disk,χ,q,h,0.;exits,profile_bath)
    gain = sink[:ir_match].gains
    # The gain applies to the whole intensity, including the incident
    # bath. A segment that turns in k never crosses its inner boundary.
    change = zeros(n)
    for k in 1:n
        index(i) = (i-1)*n - (i-1)*(i-2)÷2 + k-i+1
        face = k+1
        for i in 1:k-1
            id = index(i)
            I = bath+exits[id-1]+change[i]
            change[i] += (gain[k]-1)*I
            change[i] *= exp(-(χ[k]+inv(h))*disk.length[id])
        end
        power = dest.power_c[face]+sum(disk.area[i]*change[i] for i in 1:k)
        check = sink[:ir_power_c][face]
        tie = k<n ? _face_tie(w,1,face,cfg.radiation) : 1.
        flux = C_LIGHT*check/face_area(state.r[face],true)
        ratio = sink[:ir_shift][k]/(bath+sink[:ir_excess][k])
        scale = sum(disk.area[i]*abs(bath+exits[index(i)]+change[i]) for i in 1:k)
        defect = abs(power-check)/scale
        @assert defect<=8*n*eps(Float64)
        println(io,join((mode,step,point,dt,k,χ[k],q[k],bath,gain[k],tie,ratio,flux,defect),","))
        if face in (32,35)
            for i in 1:k
                incident = bath+exits[index(i)]+change[i]
                @assert incident>=0
                println(beams,join((mode,step,point,face,i,incident),","))
            end
        end
    end
end

function extract(lit,dir,out)
    @assert Threads.nthreads()==BLAS.get_num_threads()==1
    root = joinpath(dir,"input")
    base = Titan.load_config(joinpath(root,"config.toml"))
    bc = Experiment.read_boundary(joinpath(root,"boundary.toml"))
    replay_tables(lit,base)
    start = archived_cloud_state(root,base,1042)
    L = Experiment.check_layout(start,base)
    mkdir(out)
    open(joinpath(out,"media.csv"),"w") do io
        open(joinpath(out,"beams.csv"),"w") do beams
            println(io,"case,step,point,dt,k,chi,q,bath,gain,tie,ratio,flux,defect")
            println(beams,"case,step,point,face,ring,incident")
            for mode in ("constant","shape")
                prev = start
                for step in 1043:(mode=="constant" ? 1048 : 1058)
                    path = joinpath(dir,step>1051 ? "continued" : mode)
                    mid,c = Titan.load_checkpoint(joinpath(path,"mid-$step.h5"))
                    after,cfg = Titan.load_checkpoint(joinpath(path,"trial-$step.h5"))
                    @assert c==cfg && prev.step+1==after.step==step && cfg.radiation.reconstruct_ir==(mode=="shape")
                    @assert prev.r==mid.r==after.r && mid.step==step-1
                    old_n = build_old_stage(prev,cfg)
                    old_s = combine_bdf2_old(prev,mid,cfg;bc,old_n)
                    boundaries(io,beams,mode,mid,old_n,cfg,bc,L,after.dt,:tr)
                    boundaries(io,beams,mode,after,old_s,cfg,bc,L,after.dt,:bdf)
                    prev = after
                end
            end
        end
    end
end

extract(ARGS...)
