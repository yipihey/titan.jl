# Independent windows from real high-work attempts. Verify both
# unmodified endpoints before comparing the costs to the same clock.
include("compensated_exchange.jl")

function retry_at(lit,root,out,n)
    run_case(lit,root,out,n;control_only=true)
    base = load_config(joinpath(root,"config.toml"))
    bc = Experiment.read_boundary(joinpath(root,"boundary.toml"))
    start = archived_cloud_state(root,base,n)
    targets = [_clock(archived_cloud_state(root,base,i)) for i in n+1:n+2]
    for mode in ("exchange","storage")
        dir = mkdir(joinpath(out,mode))
        initial,cfg = upgrade(start,base)
        if mode=="storage"
            settings = config_to_dict(cfg)
            settings["hydro"]["compensated_density"] = true
            cfg = config_from_dict(settings)
            @assert isempty(initial.rho_lo)
            append!(initial.rho_lo,zeros(initial.nz))
        end
        file = joinpath(dir,"initial.h5")
        save_checkpoint(file,initial,cfg)
        @assert isequal(load_checkpoint(file),(initial,cfg))
        for parts in (1,2)
            dest = mkdir(joinpath(dir,string(parts)))
            s = copy(initial)
            goals = parts==1 ? targets[2:2] : targets
            advance_window(lit,root,dest,s,cfg,bc,goals,_->false;record_thermal=true)
            @assert _clock(s)==last(targets)
        end
    end
    verify_cloud_inputs(root,joinpath(root,"pin","prefix.sha256"),n:n+2)
end

@assert Base.isprecompiled(Base.PkgId(Titan))
@assert BLAS.get_num_threads()==Threads.nthreads()==1 && length(ARGS)==3
lit,root,out=ARGS
mkdir(out)
for n in (855,858)
    retry_at(lit,root,joinpath(out,string(n)),n)
end
