# How much of the equilibrium IR heat and pressure derivative appears
# in a formal solution on the actual cloud mesh? Offline endpoints only.
include("cloud_energy.jl")
include("verified_cloud.jl")
include("replay_tables.jl")
include("ir_shell_response.jl")
using Titan.Constants: A_RAD
using Titan.Residuals: _ir_coefficients!, _force_work, get_photo_table
using Titan.MultigroupRad: planck_group_fracs!, planck_dB_group_fracs!

function ir_inputs(s,cfg,bc,L,bath)
    (;w) = cloud_snapshot(s,cfg,bc,L)
    s.T==w.Tθ && s.rho==w.dθ && s.x_chem==w.xθ && s.E==w.Eθ ||
        error("Material changed in zero correction at step $(s.step)")
    chi,q = zeros(s.nz),zeros(s.nz)
    _ir_coefficients!(chi,q,w,bc,bath,true)
    hd = last.(w.mol_ir)
    # Explicit H2 transfer is active. Only HD contributes to mol_ir.
    # Combine its local exchange and absorption add-back analytically.
    hdsource = first.(w.mol_ir)./C_LIGHT .- hd.*bath
    absorption = s.rho .* w.kap_E[1,:]
    continuum = s.rho .* w.emiss[1,:]./C_LIGHT .- absorption.*bath
    scatter = s.rho .* w.sig_s_m[1,:]
    scattering = scatter .* (w.Eθ[1,:].-bath)
    atomic = [(t.H.Λ_bb_g[1]+t.He1.Λ_bb_g[1]+t.He2.Λ_bb_g[1])/C_LIGHT for t in w.cr_trips]
    force = [-_force_work(0.,i,s.nz,w.dmθ,w.uθ,w.chi_mom,w.Fθ,1,bc)/w.dVθ[i]/C_LIGHT
             for i in 1:s.nz]
    (;chi,q,scatter,hd,hdsource,continuum,absorption,scattering,atomic,force,
      gas=s.rho .* w.en .+ w.pθ,pressure=copy(w.pθ))
end

function ir_probe(s,cfg,bc,L,bath,out,zones)
    x = ir_inputs(s,cfg,bc,L,bath)
    kernel = ir_kernel(s.r,x.chi,x.scatter,C_LIGHT*s.dt)
    other = [ir_kernel(s.r,x.chi,x.scatter,C_LIGHT*s.dt*f) for f in (0.5,2.)]
    for i in 1:s.nz
        Experiment.append_row(joinpath(out,"opacity.csv"),(;step=s.step,zone=i,chi=x.chi[i],
            scatter=x.scatter[i],continuum=x.absorption[i],hd=x.hd[i]))
    end
    for j in zones
        T = s.T[j]
        weight = planck_dB_group_fracs!(zeros(L.ng),T,L.ng,cfg.radiation.edges_ev)[1]
        eq = 4A_RAD*T^4*weight
        k = ir_thermal_response(kernel,j)
        dr = s.r[j+1]-s.r[j]
        bg = (;step=s.step,zone=j,time_s=s.time,time_lo_s=s.time_lo,dt_s=s.dt,
              r_cm=s.r[j+1],dr,rho=s.rho[j],T,weight,eq,chi=x.chi[j],hd=x.hd[j],
              scatter=x.scatter[j],depth=x.chi[j]*dr,light=C_LIGHT*s.dt/dr,
              unit_E=k.energy,unit_P=k.pressure,unit_direct=k.direct,k.defect,k.balance)
        all(isfinite,values(bg)) || error("Invalid IR kernel")
        Experiment.append_row(joinpath(out,"medium.csv"),bg)
        function sample(delta)
            tmp = copy(s)
            tmp.T[j] *= 1+delta
            ir_inputs(tmp,cfg,bc,L,bath)
        end
        # Halve the fractional probe, as in cloud_wave.jl. Differentiate
        # both opacity and source with the same signed angular history.
        for h in (2.0^-12,2.0^-13)
            a,b = sample(-h),sample(h)
            dchi,dq = (b.chi.-a.chi)./(2h),(b.q.-a.q)./(2h)
            v = ir_material_response(kernel,s.ir_history,x.q,dchi,dq,j)
            gas = (b.gas[j]-a.gas[j])/(2h)
            pg = (b.pressure[j]-a.pressure[j])/(2h)
            row = (;step=s.step,zone=j,h,gas,pg,dchi=dchi[j],dq=dq[j],v.energy,
                   v.pressure,v.direct,v.defect,ir_to_gas=(v.energy+v.pressure)/gas,
                   equilibrium_to_gas=4eq/(3gas))
            all(isfinite,values(row)) || error("Invalid temperature derivative")
            Experiment.append_row(joinpath(out,"response.csv"),row)
            if h==2.0^-13
                ratio(v) = (v.energy+v.pressure)/gas
                probe(k) = ratio(ir_material_response(k,s.ir_history,x.q,dchi,dq,j))
                function part(source,extinction=nothing)
                    slope(key) = (getproperty(b,key).-getproperty(a,key))./(2h)
                    dc = isnothing(extinction) ? zeros(s.nz) : slope(extinction)
                    ratio(ir_material_response(kernel,s.ir_history,x.q,dc,slope(source),j))
                end
                hd = part(:hdsource,:hd)
                continuum = part(:continuum,:absorption)
                scatter = part(:scattering,:scatter)
                atomic,work = part(:atomic),part(:force)
                parts = (;step=s.step,zone=j,half=probe(other[1]),twice=probe(other[2]),
                          hd,continuum,scatter,atomic,work,
                          remaining=ratio(v)-(hd+continuum+scatter+atomic+work))
                all(isfinite,values(parts)) || error("Invalid IR decomposition")
                Experiment.append_row(joinpath(out,"parts.csv"),parts)
            end
        end
    end
end

function ir_history_probe(tables,root,pin,out,zones,steps;replay=nothing)
    # The matched history branches at 34. Verify its parent and require
    # the independently pinned trial file at every requested step.
    replaying = !isnothing(replay)
    checked = replaying ? [34] : steps
    verify_cloud_inputs(root,pin,checked)
    latest,cfg,bc = Experiment.restore(root)
    !isempty(zones) && allunique(zones) && all(j -> 1<=j<=latest.nz,zones) ||
        error("Expected distinct shell numbers on this mesh")
    if replaying
        trial,manifest = replay
        !isempty(steps) && issorted(steps) && allunique(steps) && first(steps)>only(checked) ||
            error("Expected increasing trial steps after the branch")
        hashes = Dict(file => sha for (sha,file) in split.(readlines(manifest)))
    end
    replay_tables(tables,cfg)
    L = Experiment.check_layout(latest,cfg)
    edges = cfg.radiation.edges_ev
    cfg.radiation.transient_ir && get_photo_table(L.ng,edges).g_ir==1 &&
        bc.rad_inner===:reflect && bc.rad_outer===:cmb || error("Different IR setup")
    Tb = bc.T_rad_outer>=0 ? bc.T_rad_outer : cfg.radiation.t_cmb
    bath = A_RAD*Tb^4*planck_group_fracs!(zeros(L.ng),Tb,L.ng,edges)[1]
    mkdir(out)
    for step in steps
        s = if !replaying
            archived_cloud_state(root,cfg,step)
        else
            name = "trial-$step.h5"
            path = joinpath(trial,name)
            Experiment.digest(path)==hashes[name] || error("Different replay")
            st,c = load_checkpoint(path)
            c==cfg && st.step==step && st.r==latest.r || error("Different solver controls or grid")
            st
        end
        ir_probe(s,cfg,bc,L,bath,out,zones)
    end
    verify_cloud_inputs(root,pin,checked)
end

if abspath(PROGRAM_FILE)==(@__FILE__)
    replay = length(ARGS)>=9 && ARGS[6]=="--replay" ? ARGS[7:8] : nothing
    steps = parse.(Int,ARGS[(isnothing(replay) ? 6 : 9):end])
    ir_history_probe(ARGS[1:4]...,parse.(Int,split(ARGS[5],',')),steps;replay)
end
