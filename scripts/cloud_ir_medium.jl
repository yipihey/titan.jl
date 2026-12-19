# Archive a prescribed medium for the independent time-dependent IR test.
# Read the same effective emission and absorption as the radiation energy
# row. Do not insert a separate H₂ line luminosity into the continuum.
include("cloud_energy.jl")
include("verified_cloud.jl")
include("cloud_ir_segments.jl")
include("replay_tables.jl")
include("cloud_colliders.jl")
using Titan.PrimordialNet: hd_cooling
using Titan.Constants: A_RAD
using Titan.MultigroupRad: planck_group_fracs!, planck_dB_group_fracs!

function ir_medium(tables,root,prefix,out,last,parent...)
    parts,_ = ir_segments(root,prefix,last,parent...)
    replay_tables(tables,root)
    initial,c = load_checkpoint(joinpath(first(parts).path,"ck","ck_000000000.h5"))
    initial.step==0 && initial.time==0 && initial.r[1]==0 || error("Need the full history")
    function observe(st,cfg,bc,w)
        cfg==c && initial.r==st.r && bc.rad_inner==:reflect && bc.rad_outer==:cmb ||
            error("Changed configuration, boundary or geometry")
        T = bc.T_rad_outer>=0 ? bc.T_rad_outer : cfg.radiation.t_cmb
        ng = cfg.radiation.ngroups
        edges = cfg.radiation.edges_ev
        B = A_RAD*T^4*planck_group_fracs!(zeros(ng),T,ng,edges)[1]
        boost = (4/3)*A_RAD*T^4*planck_dB_group_fracs!(zeros(ng),T,ng,edges)[1]
        cfg.microphysics.include_deuterium && cfg.microphysics.include_h2_ali ||
            error("Expected deuterium and explicit H₂ transfer")
        if st.step==1
            initial.E[1,:]==fill(B,st.nz) || error("Initial IR energy is not the incident bath")
            initial.F[1,:]==-boost.*initial.u || error("Unexpected initial comoving flux")
        end
        open(joinpath(out,"medium.csv"),"a") do f
            for k in 1:st.nz
                ρ = st.rho[k]
                sp = colliders(st,cfg,k)
                frac = planck_group_fracs!(zeros(ng),st.T[k],ng,edges)[1]
                hd(E) = hd_cooling(st.T[k],sp.nH,sp.nH2,sp.nHD,E,frac)
                trip = w.cr_trips[k]
                atom = trip.H.Λ_bb_g[1]+trip.He1.Λ_bb_g[1]+trip.He2.Λ_bb_g[1]
                hd(st.E[1,k])+atom==w.Λ_line[1,k] || error("Unidentified group 1 line component")
                # The existing HD rate is affine in E_IR. Preserve its
                # exact LTE zero when changing the replayed field.
                hd_emit = hd(0.)/C_LIGHT
                hd_absorb = hd_emit/(A_RAD*st.T[k]^4*frac)
                row = (;step=st.step,time_s=st.time,dt_s=st.dt,shell=k,r=st.r[k+1],B,
                       evolved=st.E[1,k],absorb=ρ*w.kap_E[1,k],scatter=ρ*w.sig_s_m[1,k],
                       continuum=ρ*w.emiss[1,k]/C_LIGHT,group_lines=w.Λ_line[1,k]/C_LIGHT,
                       v=st.u[k+1],hd_emit,hd_absorb,atomic=atom/C_LIGHT,time_lo_s=st.time_lo)
                all(isfinite,values(row)) || error("Nonfinite IR data")
                st.step==k==1 && println(f,join(keys(row),","))
                println(f,join(values(row),","))
            end
        end
    end
    length(parts)>1 && mkdir(out)
    for part in parts
        dest = length(parts)==1 ? out : joinpath(out,"from_$(part.start)")
        energy_history(part.path,dest,part.start+1,part.stop,3;observe)
    end
end

if abspath(PROGRAM_FILE)==(@__FILE__)
    length(ARGS) in (5,7) || error("Expected TABLES RUN PREFIX NEW_OUT LAST [PARENT PARENT_PREFIX]")
    ir_medium(ARGS[1:4]...,parse(Int,ARGS[5]),ARGS[6:end]...)
end
