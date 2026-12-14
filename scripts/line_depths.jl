# Reconstruct signed H₂ optical depths from saved level populations.
# julia --project=. scripts/line_depths.jl TABLE_ROOT NEW_DIR RUN FIRST LAST
include("bath_depths.jl")
using Titan.Constants: C_LIGHT, M_H, K_BOLTZ
using Titan.H2Lines: _update_lines!
using Titan.MeshMotion: zone_volume
using Titan.Residuals: _line_colliders

# Observer at rest with respect to the centre. At zero frequency offset
# both radial legs have the same Gaussian weight, even for moving gas.
# The absolute bound applies at every frequency and impact parameter:
# no shifted Gaussian can exceed its own peak. Keep inversions signed
# in the actual ray. The continuum is a separate diagnostic.
function radial_line(r,u,α,η,width,volume)
    static = moving = spont = 0.0
    χ = similar(width)
    for k in eachindex(width)
        peak = α[k]/(sqrt(π)*width[k])
        χ[k] = abs(peak)
        depth = 2(r[k+1]-r[k])*peak
        shift = (u[k]+u[k+1])/2
        static += depth
        moving += depth*exp(-(shift/width[k])^2)
        spont += η[k]*volume[k]
    end
    (;static,moving,bound=sightlines(r,χ).upper,spont)
end

function line_inputs(st,cfg,tables)
    cfg.microphysics.include_h2_ali && st.nh2lev > 0 &&
        tables.source_sha256 == cfg.microphysics.h2_tables_sha256 ||
        error("Expected a coupled state and its verified H₂ tables")
    cfg.mesh.geometry == :spherical && cfg.mesh.regular_centre ||
        error("Expected a regular spherical cloud")
    r,u = copy(st.r),copy(st.u)
    r[1] = u[1] = 0.0  # same regular origin as the formal sweep
    x,Y = st.x_chem,st.Y_nuc
    n = [_line_colliders(cfg,st.rho[k],view(x,:,k),view(Y,:,k)).nH2 for k in 1:st.nz]
    volume = [zone_volume(r[k],r[k+1],true) for k in 1:st.nz]
    width = sqrt.((K_BOLTZ/M_H) .* st.T)
    model = tables.model
    shape = (length(model.transitions),st.nz)
    coeff = (;α=zeros(shape),η=zeros(shape))
    _update_lines!(coeff,model,st.h2_pops,n)
    (;r,u,width,volume,model,coeff)
end

function line_depths(st,cfg,tables)
    (;r,u,width,volume,model,coeff) = line_inputs(st,cfg,tables)
    map(enumerate(model.transitions)) do (i,tr)
        a = radial_line(r,u,view(coeff.α,i,:),view(coeff.η,i,:),width,volume)
        upper,lower = model.levels[tr.u],model.levels[tr.l]
        # η is integrated over velocity, per steradian. Convert to
        # frequency and integrate the isotropic emissivity over 4π.
        power = 4π*tr.ν/C_LIGHT*a.spont
        (;step=st.step,line=i,vu=upper.v,Ju=upper.J,vl=lower.v,Jl=lower.J,
          wavelength_um=1e4*C_LIGHT/tr.ν,tau_static=a.static,tau_systemic=a.moving,
          abs_bound=a.bound,spontaneous_erg_s=power)
    end
end

function audit_lines(root,out,dir,first_step,last_step)
    final,cfg,_ = Experiment.restore(dir)
    0 <= first_step <= last_step <= final.step || error("Expected saved step interval")
    tables = Experiment.H2Inputs.load(root)
    mkdir(out)
    open(joinpath(out,"lines.csv"),"w") do io
        for step in first_step:last_step
            path = joinpath(dir,"ck","ck_"*lpad(step,9,'0')*".h5")
            hash = Experiment.digest(path)
            st,c = load_checkpoint(path)
            c == cfg && st.step == step && Experiment.digest(path) == hash ||
                error("Checkpoint mismatch at $step")
            rows = line_depths(st,cfg,tables)
            step == first_step && println(io,join(keys(first(rows)),','))
            for row in rows
                all(isfinite,values(row)) || error("Invalid line $(row.line) at $step")
                println(io,join(values(row),','))
            end
            deepest = argmax(row->abs(row.tau_systemic),rows)
            row = (;step,t_s=st.time,T_c=st.T[1],rho_c=st.rho[1],line=deepest.line,
                   deepest.tau_systemic,abs_bound=maximum(x->x.abs_bound,rows),
                   spontaneous_erg_s=sum(x->x.spontaneous_erg_s,rows),sha256=hash)
            Experiment.append_row(joinpath(out,"depths.csv"),row)
        end
    end
end

if abspath(PROGRAM_FILE) == @__FILE__
    length(ARGS)==5 || error("Expected TABLE_ROOT NEW_DIR RUN FIRST LAST")
    audit_lines(ARGS[1:3]...,parse.(Int,ARGS[4:5])...)
end
