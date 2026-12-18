# Extract the coefficients at saved endpoints. Never change a checkpoint.
include("../scripts/cloud_energy.jl")
include("../scripts/verified_cloud.jl")
include("../scripts/replay_tables.jl")
using Titan.MultigroupRad: planck_dB_group_fracs!
using Titan.Constants: A_RAD
using Titan.Residuals: _ir_coefficients!, _group_exchange
using LinearAlgebra: BLAS

# Signed local source at fixed radiation, abundances and density. The
# explicit H2 line field exchanges energy separately from these groups.
function response(s,cfg,bc,L,k,out)
    scratch=copy(s)
    function probe(h)
        scratch.T[k]=s.T[k]*(1+h)
        (;old,w)=cloud_snapshot(scratch,cfg,bc,L)
        [w.Λ_line[g,k]-w.dθ[k]*_group_exchange(w,old,g,k,1.,cfg.radiation.compensated_exchange)
         for g in 1:L.ng]
    end
    # Use the same first two spacings as cloud_heat_exchange, then
    # halve once more to check truncation against floating point noise.
    for h in (2.0^-11,2.0^-12,2.0^-13)
        low,high=probe(-h),probe(h)
        for g in 1:L.ng
            @assert isfinite(low[g]) && isfinite(high[g])
            Experiment.append_row(joinpath(out,"sources.csv"),
                (;step=s.step,k,g,h,low=low[g],high=high[g]))
        end
    end
end

function sample_parcel(root,out,steps,zones,probes)
    pin=joinpath(root,"pin","prefix.sha256")
    latest,cfg,bc=verified_replay_context(root,pin,steps)
    L=Experiment.check_layout(latest,cfg)
    @assert L.ng==6 && cfg.radiation.transient_ir && cfg.microphysics.include_h2_ali
    @assert cfg.radiation.edges_ev[1]==0.7551 && bc.T_rad_outer==54.5
    for step in steps
        s=archived_cloud_state(root,cfg,step)
        @assert s.r==latest.r
        (;w)=cloud_snapshot(s,cfg,bc,L)
        @assert w.dθ==s.rho && w.Tθ==s.T && w.Eθ==s.E
        ext=zeros(s.nz)
        _ir_coefficients!(ext,similar(ext),w,bc,A_RAD*bc.T_rad_outer^4,true)
        for k in zones
            T=s.T[k]
            rho=s.rho[k]
            weights=planck_dB_group_fracs!(zeros(L.ng),T,L.ng,cfg.radiation.edges_ev)
            # One zone per row. Face quantities refer to the outer face.
            row=(;step,k,T,rho,r=s.r[k+1],ell=w.ell_if[k+1],speed=s.w[k+1],
                 cp=w.cp_z[k],delta=w.del_z[k],flux=w.F_conv[k+1],hd=w.mol_ir[k][2],
                 ext=ext[k])
            @assert all(isfinite,values(row))
            Experiment.append_row(joinpath(out,"zones.csv"),row)
            for g in 1:L.ng
                band=(;step,k,g,weight=weights[g],energy=s.E[g,k],
                      absorption=w.kap_E[g,k],scattering=w.sig_s_m[g,k])
                @assert all(isfinite,values(band))
                Experiment.append_row(joinpath(out,"bands.csv"),band)
            end
        end
        for k in probes
            response(s,cfg,bc,L,k,out)
        end
    end
    verify_cloud_inputs(root,pin,steps)
end

function measure(tables,cloud,hot,out)
    @assert Threads.nthreads()==BLAS.get_num_threads()==1
    cfg=Titan.load_config(joinpath(cloud,"config.toml"))
    @assert cfg==Titan.load_config(joinpath(hot,"config.toml"))
    replay_tables(tables,cfg)
    mkdir(out)
    sample_parcel(cloud,mkdir(joinpath(out,"cold")),[0,55,75,82,83,94,104,105,108,116,132,133],
                  134:139,136:137)
    sample_parcel(hot,mkdir(joinpath(out,"hot")),[1196,1308],1:100,[1,12,17,21,32,33,56])
end

measure(ARGS...)
