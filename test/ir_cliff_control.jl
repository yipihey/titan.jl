# Separate the effect of time and path resolution at the first hot IR retry.
include("ir_path_resolution.jl")
include("../scripts/cloud_window_steps.jl")

function fixed_cliff(lit,root,out)
    @assert Threads.nthreads()==BLAS.get_num_threads()==1
    load(n) = Titan.load_checkpoint(joinpath(root,"ck","ck_"*lpad(n,9,'0')*".h5"))
    start,cfg = load(673)
    accepted,c = load(674)
    @assert cfg==c==Titan.load_config(joinpath(root,"config.toml"))
    bc = Experiment.read_boundary(joinpath(root,"boundary.toml"))
    replay_tables(lit,cfg)
    (;w,geo,χ,q,bath) = frozen_medium(start,cfg,bc)
    exact = record_medium(start,cfg,out,w,geo,χ,q,bath)
    # The same material, incoming CMB, impact annuli and old profile on
    # every subdivision. A steady reference must have zero time derivative.
    for method in (:constant,:shape)
        shape=method===:shape
        sweep=shape ? shaped(bath) : Rays.advance!
        for p in (1,2,4,8,16)
            initial=split_history(start.ir_history,geo.disk,χ,q,bath,p,shape)
            for dt in (accepted.dt,start.dt_next), bins in (1,8,32)
                power,avg,low=trajectory(initial,geo.disk,χ,q,bath,p,Val(shape),[dt],bins)
                file=joinpath(out,"paths.csv")
                header=!isfile(file)
                open(file,"a") do io
                    for k in 1:start.nz
                        area=face_area(start.r[k+1],true)
                        row=(;method,p,dt,bins,k,flux=C_LIGHT*power[k]/area,
                             mean_flux=C_LIGHT*avg[k]/area,low)
                        header && k==1 && println(io,join(keys(row),","))
                        println(io,join(values(row),","))
                    end
                end
            end
        end
        for dt in (accepted.dt,start.dt_next), bins in (1,8,32)
            data=exact.history
            field=nothing
            for i in 1:bins
                data,field=frozen_step(geo,data,χ,q,dt/bins,sweep)
            end
            for k in 1:start.nz
                flux=C_LIGHT*field.power_c[k+1]/face_area(start.r[k+1],true)
                Experiment.append_row(joinpath(out,"steady.csv"),(;method,dt,bins,k,flux))
            end
        end
    end
end

function finish_control(lit,root,out)
    @assert Threads.nthreads()==BLAS.get_num_threads()==1
    load(n)=Titan.load_checkpoint(joinpath(root,"ck","ck_"*lpad(n,9,'0')*".h5"))
    start,cfg=load(673)
    prev,c=load(690)
    following,d=load(691)
    @assert cfg==c==d==Titan.load_config(joinpath(root,"config.toml"))
    target=Titan.State.clock_after(_clock(start)...,start.dt_next)
    @assert _clock(prev)<target<_clock(following)
    bc=Experiment.read_boundary(joinpath(root,"boundary.toml"))
    mkdir(out)
    advance_window(lit,root,out,prev,cfg,bc,[target],i->false)
    @assert _clock(prev)==target
end

@assert Base.isprecompiled(Base.PkgId(Titan))
lit,root,dir=ARGS
fixed_cliff(lit,root,joinpath(dir,"fixed"))
finish_control(lit,root,joinpath(dir,"landing"))
