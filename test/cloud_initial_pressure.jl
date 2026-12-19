# Pressure resolution across the original core fit and the first evolved states.
include("cloud_pressure_spacing.jl")
include("../scripts/replay_tables.jl")
include("../scripts/verified_cloud.jl")

function initial_pressure(lit,root,pin,out,steps)
    @assert Threads.nthreads()==BLAS.get_num_threads()==1
    @assert first(steps)==0 && !ispath(out)
    verify_cloud_inputs(root,pin,steps)
    cfg=Titan.load_config(joinpath(root,"config.toml"))
    @assert cfg.mesh.mode===:eulerian && cfg.mesh.geometry===:spherical
    replay_tables(lit,cfg)
    for k in steps
        st=archived_cloud_state(root,cfg,k)
        old=build_old_stage(st,cfg)
        for j in 1:st.nz-1
            row=pressure_row(st,old,j,"cloud")
            Experiment.append_row(out,(;row...,u=st.u[j+1],rho=st.rho[j],T=st.T[j],w=st.w[j+1]))
        end
    end
    verify_cloud_inputs(root,pin,steps)
end

if abspath(PROGRAM_FILE)==@__FILE__
    initial_pressure(ARGS[1:4]...,parse.(Int,ARGS[5:end]))
end
