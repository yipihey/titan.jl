# Frozen-state sensitivity only. Julia arguments: TABLE_ROOT NEW_DIR COUPLED_RUN [...]
include("h2_timing.jl")
using Titan.Constants: H_PLANCK, K_BOLTZ, C_LIGHT, EV_ERG, SIGMA_SB
using Titan.MultigroupOpacity: get_opacity_table, _b_group_scaled_bs
using Titan.H2Lines: SpectralContinuum, H2ALIWorkspace, material_field!

# Give the continuum the shape of the Planck function within each group.
# Scale both Bν and its integral by exp(hν_low/kT) before dividing. This
# avoids 0/0 in cold gas, even when the spontaneous emissivity is finite.
function line_continuum(x,sink,cfg,transitions;grey=false)
    rad = cfg.radiation
    pt = get_opacity_table(rad.ngroups,rad.edges_ev).pt
    groups = [grey ? pt.g_ir : searchsortedlast(rad.edges_ev,H_PLANCK*tr.ν/EV_ERG)+1
              for tr in transitions]
    χ = zeros(length(groups),length(x.T))
    jν = similar(χ)
    for g in unique(groups)
        ids = findall(==(g),groups)
        ν0 = pt.lo_ev[g]*EV_ERG/H_PLANCK
        for (k,T) in enumerate(x.T)
            norm = 4SIGMA_SB*T^4*_b_group_scaled_bs(pt,g,T)
            norm > 0 && isfinite(norm) || error("Invalid Planck integral in group $g at $T K")
            for i in ids
                ν = transitions[i].ν
                scaled_B = (2H_PLANCK*ν^3/C_LIGHT^2) *
                    exp(-H_PLANCK*(ν-ν0)/(K_BOLTZ*T))/(-expm1(-H_PLANCK*ν/(K_BOLTZ*T)))
                χ[i,k] = x.ρ[k]*sink[:kap_P][g,k]
                jν[i,k] = x.ρ[k]*sink[:emiss][g,k]*(scaled_B/norm)
            end
        end
    end
    SpectralContinuum(χ,jν),groups
end

function compare_bands(dir,tables,out)
    st,cfg,bc = Experiment.restore(dir)
    lines = H2Coupling(tables,st.nz)
    check_h2_mode(st,cfg,lines)
    h = build_old_stage(st,cfg)
    snapshot(old) = _line_snapshot(st,old,cfg,bc,EqLayout(cfg),st.dt_next,1.0,nothing)
    sink = snapshot(h)
    _transfer!(lines,sink,cfg,bc)
    x,ref = lines.last.inputs,lines.ws
    L0 = last(ref.luminosity)
    for grey in (true,false)
        continuum,groups = line_continuum(x,sink,cfg,tables.model.transitions;grey)
        ws = H2ALIWorkspace(st.nz,tables.model)
        field = material_field!(ws,tables,x.r,x.ρ,x.T,x.n...,continuum;
            u=x.u,T_cmb=x.T_cmb,tol=1e-12)
        probe = snapshot(_with_lines(h,field,st.nz))
        power = probe[:h2_loss] .* probe[:h2_volume]
        dL = diff(ws.luminosity)
        scale = sum(abs,dL)
        row = (;run=basename(dir),st.step,grey,nlines=length(groups),outside_ir=count(!=(1),groups),
            n_gain=count(<(0),continuum.χ),escape_erg_s=last(ws.luminosity),
            delta_escape=(last(ws.luminosity)-L0)/L0,
            shell_L1=sum(abs,dL .- diff(ref.luminosity))/scale,
            max_pops_L1=maximum(sum(abs,ws.pops .- ref.pops;dims=1)),
            closure=sum(abs,power .- dL)/scale)
        Experiment.append_row(joinpath(out,"bands.csv"),row)
        println(row)
        flush(stdout)
    end
end

if abspath(PROGRAM_FILE)==(@__FILE__)
    tables = Experiment.H2Inputs.load(ARGS[1])
    out = mkdir(ARGS[2])
    foreach(dir->compare_bands(dir,tables,out),ARGS[3:end])
end
