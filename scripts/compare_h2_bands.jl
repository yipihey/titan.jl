# Frozen-state sensitivity only. Julia arguments: TABLE_ROOT NEW_DIR COUPLED_RUN [...]
include("h2_timing.jl")
using Titan.Constants: H_PLANCK, EV_ERG, SIGMA_SB
using Titan.Trbdf2: _transfer_inputs, _line_continuum
using Titan.MultigroupRad: planck_group_fracs!
using Titan.H2Lines: H2ALIWorkspace, material_field!

# Reconstruct the old first-band approximation only for this comparison.
function grey_reference(x,tables)
    ws = H2ALIWorkspace(length(x.T),tables.model)
    b = zeros(size(x.κ,1))
    emission_chi = map(eachindex(x.T)) do k
        planck_group_fracs!(b,x.T[k],length(b),x.edges)
        x.ρ[k]*x.emiss[1,k]/(4SIGMA_SB*x.T[k]^4*b[1])
    end
    field = material_field!(ws,tables,x.r,x.ρ,x.T,x.n...,x.ρ .* x.κ[1,:];
        u=x.u,T_cmb=x.T_cmb,emission_chi,tol=1e-12)
    ws,field
end

function compare_bands(dir,tables,out)
    st,cfg,bc = Experiment.restore(dir)
    lines = H2Coupling(tables,st.nz)
    check_h2_mode(st,cfg,lines)
    h = build_old_stage(st,cfg)
    snapshot(old) = _line_snapshot(st,old,cfg,bc,EqLayout(cfg),st.dt_next,1.0,nothing)
    sink = snapshot(h)
    x = _transfer_inputs(sink,cfg,bc)
    ref,greyfield = grey_reference(x,tables)
    L0 = last(ref.luminosity)
    transitions = tables.model.transitions
    continuum = _line_continuum(x,transitions)
    for grey in (true,false)
        field = grey ? greyfield : _transfer!(lines,sink,cfg,bc)
        ws = grey ? ref : lines.ws
        outside_ir = grey || size(x.κ,1)==1 ? 0 :
            count(tr->H_PLANCK*tr.ν/EV_ERG >= first(x.edges),transitions)
        n_gain = grey ? length(transitions)*count(<(0),x.κ[1,:]) : count(<(0),continuum.χ)
        probe = snapshot(_with_lines(h,field,st.nz))
        power = probe[:h2_loss] .* probe[:h2_volume]
        dL = diff(ws.luminosity)
        scale = sum(abs,dL)
        row = (;run=basename(dir),st.step,grey,nlines=length(transitions),outside_ir,n_gain,escape_erg_s=last(ws.luminosity),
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
