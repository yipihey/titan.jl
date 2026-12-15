# Re-evaluate endpoint nuclear powers from archived ABN02 states without a hydro step.
using Titan
using Titan.MeshMotion: is_spherical, zone_volume
using Titan.Constants: L_SUN
include("experiment.jl")
include("verified_cloud.jl")

function nuclear_endpoint(s)
    dm = [s.rho[k]*zone_volume(s.r[k],s.r[k+1],true) for k in 1:s.nz]
    rates = zeros(s.nz)
    proc = zeros(9,s.nz)
    for k in 1:s.nz
        rates[k], _ = Titan.NucNet.network_rates!(nothing,s.rho[k],s.T[k],view(s.Y_nuc,:,k);
                                                  proc_out=view(proc,:,k))
    end
    power = rates .* dm
    part = [sum(proc[i,:] .* dm)/L_SUN for i in axes(proc,1)]
    hot = argmax(s.T)
    peak = argmax(abs.(power))
    total = sum(power)/L_SUN
    return (;step=s.step,T_c=s.T[1],T_max=maximum(s.T),hottest=hot,
            n_nonzero=count(!iszero,power),peak_shell=all(iszero,power) ? 0 : peak,
            peak_L=power[peak]/L_SUN,L_nuc=total,L_pp=part[1],L_D=part[2],
            L_He3=part[3]+part[4],L_CNO=part[5],L_3a=part[6]+part[7],L_heavy=part[8]+part[9])
end

function nuclear_history(root,manifest,first,last)
    verify_cloud_inputs(root,manifest,first,last)
    _,cfg = Titan.load_checkpoint(joinpath(root,@sprintf("ck/ck_%09d.h5",first)))
    @assert cfg.microphysics.include_nucnet && is_spherical(cfg.mesh)
    for step in first:last
        row = nuclear_endpoint(archived_cloud_state(root,cfg,step))
        step == first && println(join(keys(row),","))
        println(join(values(row),","))
    end
    verify_cloud_inputs(root,manifest,first,last)
end

if abspath(PROGRAM_FILE) == @__FILE__
    nuclear_history(ARGS[1],ARGS[2],parse(Int,ARGS[3]),parse(Int,ARGS[4]))
end
