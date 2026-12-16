# julia --project=SOLVER scripts/thin_flux.jl [--tables=DIR] RUN NEW_DIR CHECKPOINT [...]
# Endpoint audit for spherical cloud states. Use the code and boundary of the
# calculation. No step is advanced, and no line populations are overwritten.
using Titan
using Titan.Constants: A_RAD, C_LIGHT
using Titan.Residuals: EqLayout, idx_F, compute_scales, residual!
using Titan.Trbdf2: build_old_stage
using Titan.MeshMotion: face_area, is_spherical
using Titan.MultigroupRad: flux_tie_weight, planck_dB_group_fracs!
isdefined(@__MODULE__,:Experiment) || include("experiment.jl")

function thin_snapshot(st, cfg, bc)
    rad = cfg.radiation
    is_spherical(cfg.mesh) && cfg.mesh.regular_centre && rad.enabled && bc.rad_outer == :cmb ||
        error("Expected a regular spherical cloud with a CMB boundary")
    L = EqLayout(cfg)
    dt = st.dt
    dt > 0 || error("Expected a positive step duration")
    # A snapshot must not advance the streaming IR history by another
    # timestep. Only the non-transient groups have a local thin tie.
    old = hasproperty(rad,:transient_ir) && rad.transient_ir ?
          build_old_stage(st,cfg;ir_snapshot=true) : build_old_stage(st,cfg)
    δ = zeros((st.nz+1)*L.neqn)
    R = similar(δ)
    sink = Dict{Symbol,Any}()
    # Only the weight-one flux rows below are independent of the time
    # history. H₂ line losses affect the gas row, not these rows. Evaluate
    # the continuum during the same preparation pass as the line solver.
    residual!(R,δ,st,old,compute_scales(st,cfg;dt),cfg,bc,L,dt,1.0;
              diag_out=sink,prepare_h2=true)
    h,χ = sink[:h_edd],sink[:chi_m]
    T = bc.T_rad_outer >= 0 ? bc.T_rad_outer : rad.t_cmb
    dipole = zeros(L.ng)
    if T > 0
        planck_dB_group_fracs!(dipole,T,L.ng,rad.edges_ev)
        dipole .*= (4/3)*A_RAD*T^4
    end
    (;L, R, h, χ, T, dipole)
end

function thin_faces(st, cfg, bc;groups=1:st.ngroups, observe=nothing)
    rad = cfg.radiation
    if hasproperty(rad,:transient_ir) && rad.transient_ir && 1 in groups
        error("Transient IR uses integrated ray power. Select non-transient groups.")
    end
    (;L, R, h, χ, dipole) = thin_snapshot(st,cfg,bc)
    rows = NamedTuple[]
    for g in groups
        optical(k) = st.rho[k]*χ[g,k]*(st.r[k+1]-st.r[k])
        for j in 2:st.nz
            τ = (optical(j-1)+optical(j))/2
            isfinite(τ) || error("Invalid optical depth")
            weight = flux_tie_weight(τ,rad.flux_tie_lo,rad.flux_tie_hi)
            isnothing(observe) || observe(g,j,τ,weight)
            weight == 1 || continue
            left,right = st.E[g,j-1],st.E[g,j]
            flux = st.F[g,j]
            bath = st.u[j]*dipole[g]
            target = h[g,j]*(h[g,j] >= 0 ? left : right)
            defect = (flux+bath)/C_LIGHT - target
            raw = R[(j-1)*L.neqn+idx_F(L,g)]
            face_area(st.r[j],true)*defect == raw || error("Unexpected flux row at ($g,$j)")
            scale = max(left,right,abs(flux)/C_LIGHT,abs(bath)/C_LIGHT)
            all(isfinite,(left,right,flux,bath,target,defect)) && min(left,right) >= 0 ||
                error("Invalid radiation field at ($g,$j)")
            push!(rows,(;group=g,face=j,tau=τ,h=h[g,j],left,right,flux,bath,target,defect,
                        relative=scale > 0 ? abs(defect)/scale : 0.0))
        end
    end
    rows
end

function audit(dir,out,files)
    cfg = load_config(joinpath(dir,"config.toml"))
    bc = Experiment.read_boundary(joinpath(dir,"boundary.toml"))
    mkdir(out)
    for path in files
        st,c = load_checkpoint(path)
        cfg == c || error("Wrong configuration for $path")
        sample = (;trial=basename(dirname(path)),file=basename(path),step=st.step,time_s=st.time)
        firstgroup=hasproperty(cfg.radiation,:transient_ir) && cfg.radiation.transient_ir ? 2 : 1
        rows = thin_faces(st,cfg,bc;groups=firstgroup:st.ngroups)
        for row in rows
            Experiment.append_row(joinpath(out,"faces.csv"),(;sample...,row...))
        end
        for g in firstgroup:st.ngroups
            selected = filter(r->r.group==g,rows)
            largest = isempty(selected) ? nothing : argmax(r->abs(r.defect),selected)
            worst = isempty(selected) ? nothing : argmax(r->r.relative,selected)
            peak = maximum(view(st.E,g,:))
            absmax = isnothing(largest) ? "" : abs(largest.defect)
            summary = (;sample...,group=g,interior=st.nz-1,thin=length(selected),peak,absmax,
                face=isnothing(largest) ? "" : largest.face,
                over_peak=isnothing(largest) || peak==0 ? "" : absmax/peak,
                max_relative=isnothing(worst) ? "" : worst.relative,
                relative_face=isnothing(worst) ? "" : worst.face)
            Experiment.append_row(joinpath(out,"summary.csv"),summary)
        end
    end
end

if abspath(PROGRAM_FILE)==(@__FILE__)
    include("replay_tables.jl")
    tables=!isempty(ARGS) && startswith(first(ARGS),"--tables=") ?
           split(popfirst!(ARGS),'=';limit=2)[2] : nothing
    length(ARGS)>=3 || error("Expected [--tables=DIR] RUN NEW_DIR CHECKPOINT [...]")
    if uses_cia(load_config(joinpath(ARGS[1],"config.toml")))
        isnothing(tables) && error("Pass the original CIA and H₂ tables with --tables=DIR")
        replay_tables(String(tables),ARGS[1])
    end
    audit(ARGS[1],ARGS[2],ARGS[3:end])
end
