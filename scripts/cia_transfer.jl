# Compare no CIA, band-mean CIA, and monochromatic CIA on identical gas.
include("cia_states.jl")
using Titan.Trbdf2: _line_snapshot, _line_continuum, H2Coupling, _transfer!
using Titan.Residuals: build_old_stage
using Titan.H2Lines: material_field!, H2ALIWorkspace
using Titan.Config: config_to_dict, config_from_dict
using SHA

function trial(s,cfg,bc,lines,label,out,reference)
    d = config_to_dict(cfg)
    m = d["microphysics"]
    m["include_h2_ali"] = true
    m["h2_tables_sha256"] = lines.tables.source_sha256
    m["cia_tables_sha256"] = CIAInputs.digest()
    with_cia = config_from_dict(d)
    function snapshot(c)
        _line_snapshot(s,build_old_stage(s,c),c,bc,EqLayout(c),s.dt_next,1.,nothing)
    end
    base = snapshot(cfg)
    full = snapshot(with_cia)
    # Remove all CIA from the line background, including its emission.
    # Exact agreement tests that the other continuum sources are unchanged.
    base[:kap_P] == full[:h2_background_kap] || error("Changed background extinction")
    base[:emiss] == full[:h2_background_emiss] || error("Changed background emission")
    if s.nh2lev == 0
        # These historical Eulerian fixtures predate coupled evolution.
        # Provide their endpoint values only to the ray input adapter.
        for (key,v) in ((:h2_r,s.r),(:h2_u,s.u),(:h2_rho,s.rho),(:h2_T,s.T),
                        (:h2_x,s.x_chem),(:h2_Y,s.Y_nuc))
            full[key] = v
        end
    end
    _transfer!(lines,full,with_cia,bc)
    x = lines.last.inputs
    ref = lines.ws
    ws = H2ALIWorkspace(s.nz,lines.tables.model)
    for mode in ("absent","group","spectral")
        if mode == "spectral"
            w = ref
        else
            source = mode == "absent" ? base : full
            input = (;x...,κ=source[:kap_P],emiss=source[:emiss],cia_sha="")
            continuum = _line_continuum(input,lines.tables.model.transitions)
            material_field!(ws,lines.tables,x.r,x.ρ,x.T,x.n...,continuum;
                            u=x.u,T_cmb=x.T_cmb,tol=1e-12)
            w = ws
            if mode=="absent" && s.nh2lev>0
                # Run 39 predates the hydrogen rate corrections. Compare
                # against the immediate pre-CIA solver at the same state.
                arrays = (w.pops,w.luminosity,base[:kap_P],base[:emiss])
                hashes = [bytes2hex(sha256(reinterpret(UInt8,vec(a)))) for a in arrays]
                hashes == reference[s.step] || error("Pre-CIA control changed at step $(s.step)")
            end
        end
        vol = [Titan.MeshMotion.zone_volume(x.r[k],x.r[k+1],true) for k in 1:s.nz]
        gas = vol .* (w.Λ_net .- w.Λ_cont)
        row = (;label,s.step,mode,escaped_erg_s=last(w.luminosity),
            net_erg_s=sum(vol .* w.Λ_net),returned_erg_s=sum(vol .* w.Λ_cont),
            core_loss_erg_g_s=(w.Λ_net[1]-w.Λ_cont[1])/s.rho[1],
            shell_change=sum(abs,diff(w.luminosity) .- diff(ref.luminosity))/sum(abs,diff(ref.luminosity)),
            max_pop_change=maximum(sum(abs,w.pops .- ref.pops;dims=1)),
            closure=sum(abs,gas .- diff(w.luminosity))/sum(abs,vol .* w.Λ_net))
        all(isfinite,values(row)[4:end]) || error("Nonfinite CIA sensitivity")
        Experiment.append_row(joinpath(out,"transfer.csv"),row)
    end
end

function compare(root,manifest,tables,baseline,out)
    reference = Dict(parse(Int,r[1])=>r[3:end] for r in split.(readlines(baseline)[2:end],','))
    steps = [0,147,221]
    verify_cloud_inputs(root,manifest,steps)
    data = Experiment.H2Inputs.load(tables)
    bc = Experiment.read_boundary(joinpath(root,"boundary.toml"))
    cfg = Titan.load_config(joinpath(root,"config.toml"))
    d = config_to_dict(cfg)
    d["microphysics"]["cia_tables_sha256"] = CIAInputs.digest()
    CIAInputs.register(tables,config_from_dict(d),data)
    mkdir(out)
    for step in steps
        s,c = load_checkpoint(joinpath(root,@sprintf("ck/ck_%09d.h5",step)))
        c==cfg && s.step==step || error("Cloud mismatch")
        trial(s,c,bc,H2Coupling(data,s.nz),"fit",out,reference)
    end
    for label in ("dense","bounce")
        s,c,boundary = Experiment.reference(label,-1.)
        trial(s,c,boundary,H2Coupling(data,s.nz),label,out,reference)
    end
    verify_cloud_inputs(root,manifest,steps)
end

if abspath(PROGRAM_FILE)==@__FILE__
    compare(ARGS...)
end
