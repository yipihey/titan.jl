# Isolate the spatial response of the production viscosity on the cloud grid.
# This is an ideal gas verification problem, never a continuation of the cloud.
using Titan, Titan.Constants, Titan.MeshMotion, Titan.Residuals, Titan.Driver
using LinearAlgebra: BLAS
include("../scripts/experiment.jl")
include("../scripts/verified_cloud.jl")

function mesh(r,parts)
    edges=[0.]
    for k in 1:length(r)-1
        a,b=r[k],r[k+1]
        for i in 1:parts-1
            push!(edges,iszero(a) ? b*i/parts : a*(b/a)^(i/parts))
        end
        push!(edges,b)
    end
    @assert edges[1:parts:end]==r && all(diff(edges).>0)
    edges
end

function solve(out,edges,parts,nt,ref)
    # Match the 100-zone Noh fixture in test_benchmarks_100z.jl.
    speed,rho,temp=1e6,1e-10,0.1
    tend=3ref/speed
    h=tend/nt
    cfg=TitanConfig(mesh=MeshConfig(geometry=:spherical,mode=:eulerian,regular_centre=true),
        hydro=HydroConfig(gravity=:none),radiation=RadiationConfig(enabled=false),
        microphysics=MicrophysicsConfig(eos=:ideal,gamma_ideal=5/3,mu_ideal=1.,
            kinetics=:none,include_deuterium=false,include_h2_ali=false,
            include_nucnet=false,include_neutrinos=false),
        convection=ConvectionConfig(enabled=false),
        solver=SolverConfig(integrator=:trbdf2,dt_init=h/50,dt_min=1e-4,dt_max=h,t_stop=tend,
                            max_steps=10nt,newton_tol=1e-6,dterr_rtol=0.03,use_krylov=false))
    n=length(edges)-1
    s=SimState(n,cfg)
    s.r.=edges
    s.rho.=rho
    s.T.=temp
    s.u.=-speed
    s.u[1]=s.m[1]=0.
    for k in 1:n
        s.m[k+1]=s.m[k]+rho*zone_volume(edges[k],edges[k+1],true)
    end
    bc=BoundarySpec(inner_kind=:wall,outer_kind=:inflow,u_outer=-speed,rho_outer=rho,T_outer=temp)
    reason,count=run!(s,cfg,bc)
    @show parts nt reason count s.time
    flush(stdout)
    @assert reason==:t_stop && s.time==tend && s.r==edges && iszero(s.u[1])
    for k in 1:n
        Experiment.append_row(out,(;parts,nt,count,k,ref,time=s.time,rin=edges[k],r=edges[k+1],
            density=s.rho[k],temperature=s.T[k],velocity=s.u[k+1]))
    end
end

function benchmark(root,out)
    @assert !ispath(out) && Threads.nthreads()==BLAS.get_num_threads()==1
    verify_cloud_inputs(root,joinpath(root,"pin/prefix.sha256"),[1132])
    cfg=Titan.load_config(joinpath(root,"config.toml"))
    s=archived_cloud_state(root,cfg,1132)
    # Put the analytic discontinuity on the reported shock face at step 1132.
    r=s.r[1:31]
    ref=r[19]
    @assert r[end]>4ref
    for name in (:av_zone,:cq1,:cq2,:cqvis)
        @assert getfield(cfg.hydro,name)==getfield(HydroConfig(),name)
    end
    for parts in (1,2,4,8), nt in (240parts,480parts)
        solve(out,mesh(r,parts),parts,nt,ref)
    end
end

benchmark(ARGS...)
