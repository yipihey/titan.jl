# Compare endpoints of the *same partition* of one step. The ledger
# uses double-length storage, while EOS evaluations are still Float64.
include("compare_fine_energy.jl")
include("../scripts/verified_cloud.jl")
using Titan.State: density_tail

function decompose(lit,root,data,out,finish)
    @assert Threads.nthreads()==BLAS.get_num_threads()==1 && !ispath(out)
    pin=joinpath(root,"pin","prefix.sha256")
    stop,cfg,bc=verified_replay_context(root,pin,finish-1:finish)
    @assert cfg.mesh.geometry==:spherical && cfg.mesh.mode==:eulerian
    @assert cfg.hydro.compensated_density && cfg.radiation.compensated_exchange
    replay_tables(lit,cfg)
    mkdir(out)
    for p in (1,2,4)
        step=finish+p-1
        function endpoint(name)
            s,c=load_checkpoint(joinpath(data,name,string(p),"trial-$step.h5"))
            @assert c==cfg && s.r==stop.r && s.step==step && (s.time,s.time_lo)==(stop.time,stop.time_lo)
            s
        end
        a,b=endpoint("original"),endpoint("candidate")
        p==1 && @assert isequal(a,stop)
        A,B=(_energy_components(s,cfg,bc.ext_halo) for s in (a,b))
        d=map((x,y)->Float64(y-x),A,B)
        gas_a,gas_b=shell_energies(a,cfg),shell_energies(b,cfg)
        forward=gas_direction(a,b,cfg)
        backward=-gas_direction(b,a,cfg)
        thermal=gas_direction(a,b,cfg;temperature_only=true)
        gas=BigFloat(0)
        for k in 1:a.nz
            diff=gas_b[k].energy-gas_a[k].energy
            gas+=diff
            V=zone_volume(a.r[k],a.r[k+1],true)
            mass=(BigFloat(a.rho[k])+density_tail(a,k))*V
            Experiment.append_row(joinpath(out,"shell.csv"),(;parts=p,k,r=a.r[k+1],mass=Float64(mass),
                T=a.T[k],dT=b.T[k]-a.T[k],spacing_T=eps(a.T[k]),gas=Float64(diff),
                spacing_U=Float64(gas_a[k].spacing),from_T=thermal[k],
                forward=forward[k],backward=backward[k]))
        end
        Experiment.append_row(joinpath(out,"components.csv"),(;parts=p,d...,gas=Float64(gas),
            shift=Float64(sum(map(-,values(B),values(A))))))
    end
    verify_cloud_inputs(root,pin,finish-1:finish)
end

decompose(ARGS[1:4]...,parse(Int,ARGS[5]))
