"""
Explorer frame recorder for Titan.jl v2: writes the data format of the v1 "Pop III explorer" web page
(`frames.f32`, `frames.json`, `track.csv`; see `popiii-proto:julia/runrec.jl`) from a live run or from checkpoints.

SINGLE SOURCE OF PHYSICS.  A frame does not re-implement any formula of the solver.  `explorer_frame` evaluates the
solver's own `residual!` once at `δ = 0`, `θ = 1` (the state itself) with the write-only sink `diag_out`, which receives the
locals the residual computes (group opacities, Eddington factors, conduction opacity, convective flux, H⁻ density, nuclear
rates by process, ...).  What is left here is bookkeeping: unit conversion, cell averaging, logarithms, cumulative optical
depth, and the definitions of the scalars.  Non-finite values are written as NaN (`null` in JSON); nothing is clamped.

Per-group conventions: group g = 1..ng (default six: IR | opt | LW | HI | HeI | HeII).
"""
module ExplorerFrame

using Printf
using ..Constants: C_LIGHT, G_NEWTON, SIGMA_SB, A_RAD, M_SUN, R_SUN, L_SUN, YR_S, M_H
using ..Config: TitanConfig
using ..TDC: parcel_terms
using ..State: SimState
using ..Trbdf2: H2Coupling, check_h2_mode, _line_snapshot, _transfer!, _with_lines
using ..MeshMotion: is_spherical, face_area
using ..MultigroupRad: planck_group_fracs!, inv_kappa_cond
using ..PrimordialNet: I_HP, I_H2, I_HEP, I_HEPP, I_DP, I_HD
using ..NucNet: IDX as NUC_IDX, AA as NUC_AA, NS as NNUC_NS
using ..Residuals: BoundarySpec, EqLayout, eval_eos, build_old_stage, compute_scales, residual!

export core_MR, explorer_frame, ExplorerFrameData, ExplorerRecorder, recorder_open, record_frame!, append_perf!, record_step!,
       export_checkpoint_dir, GROUP_NAMES

const GROUP_NAMES = ("IR", "opt", "LW", "HI", "HeI", "HeII")

using ..StellarDiagnostics: core_MR, surfaces

"""One frame: ordered `(key, description, values[n])` fields and the scalars (`scal_names`, `scalars`), all Float64."""
struct ExplorerFrameData
    fields::Vector{Tuple{String,String,Vector{Float64}}}
    scal_names::Vector{String}
    scalars::Vector{Float64}
end

@inline _l10(x) = (isfinite(x) && x > 0) ? log10(x) : NaN
@inline _avg(v) = 0.5 .* (v[1:end-1] .+ v[2:end])
_nanavg(v) = [(a = v[i]; b = v[i+1]; isnan(a) ? b : isnan(b) ? a : 0.5 * (a + b)) for i in 1:length(v)-1]

"""Surface-inward cumulative optical depth at the `n + 1` interfaces from zone extinction `chi_rho = χ ρ` [cm⁻¹]."""
function _tau_interfaces(chi_rho::AbstractVector, r::AbstractVector)
    n = length(chi_rho)
    τ = zeros(n + 1)
    for k in n:-1:1
        τ[k] = τ[k + 1] + chi_rho[k] * (r[k + 1] - r[k])
    end
    return τ
end

_photo(τ) = (k = findlast(>(2 / 3), τ); k === nothing ? 0 : k)

"""
    explorer_frame(st, cfg; bc, L = EqLayout(cfg), dt = ..., sink = Dict{Symbol,Any}()) -> ExplorerFrameData

All zone fields and scalars of one explorer frame for the state `st` (one residual evaluation at δ = 0, θ = 1 with the
diagnostic sink).  `bc` must be the run's `BoundarySpec` (boundary radiation and the external halo enter the Eddington
factors and the convective flux).  v1 keys are used wherever the quantity is the same; see each description string.
"""
function explorer_frame(st::SimState, cfg::TitanConfig; bc::BoundarySpec, lines::Union{Nothing,H2Coupling}=nothing, L::EqLayout = EqLayout(cfg),
                        dt::Float64 = (st.dt_next > 0 ? st.dt_next : (st.dt > 0 ? st.dt : 1.0)),
                        sink::Dict{Symbol,Any} = Dict{Symbol,Any}())
    n = st.nz; nb = n + 1; ng = st.ngroups
    sph = is_spherical(cfg.mesh)
    empty!(sink)
    old = build_old_stage(st, cfg; ir_snapshot=true)
    if lines !== nothing
        check_h2_mode(st,cfg,lines)
        snapshot = _line_snapshot(st,old,cfg,bc,L,dt,1.0,nothing)
        field = _transfer!(lines,snapshot,cfg,bc)
        lines.ws.pops == st.h2_pops || error("Endpoint H₂ populations differ from replay")
        old = _with_lines(old,field,n)
    end
    sc = compute_scales(st, cfg)
    δ = zeros(Float64, L.neqn * nb)
    R = zeros(Float64, L.neqn * nb)
    residual!(R, δ, st, old, sc, cfg, bc, L, dt, 1.0; diag_out = sink)

    nanv = fill(NaN, n)
    has(k) = haskey(sink, k)
    r = st.r; m = st.m
    reg_c = sph && cfg.mesh.regular_centre
    rc = [sph ? (r_in = (reg_c && k == 1) ? 0.0 : max(r[k], 0.0); r_out = max(r[k + 1], 0.0);
                 r_out > 0.0 ? r_out * cbrt(0.5 * (1.0 + min(r_in / r_out, 1.0)^3)) : 0.0) :
                0.5 * (r[k] + r[k + 1]) for k in 1:n]
    mc = [0.5 * (((reg_c && k == 1) ? 0.0 : max(m[k], 0.0)) + max(m[k + 1], 0.0)) for k in 1:n]
    A = [face_area(r[j], sph) for j in 1:nb]            # 4π r² (spherical)
    ρ = st.rho; T = st.T
    Etot = ng > 0 ? vec(sum(st.E; dims = 1)) : zeros(n)
    Ftot = ng > 0 ? vec(sum(st.F; dims = 1)) : zeros(nb)
    Lrad = A .* Ftot ./ L_SUN                                   # interface luminosity [L☉]
    Lrad_c = _avg(Lrad)

    F = Tuple{String,String,Vector{Float64}}[]
    add!(k, d, v) = (push!(F, (k, d, Float64.(v))); nothing)

    # ---- optical depth: grey Rosseland (rad-only, multigroup Rosseland mean of the TDC block) and per group ----
    kapR = has(:kapR) ? sink[:kapR] : nanv
    τR = _tau_interfaces(kapR .* ρ, r)
    τRc = _avg(τR)

    # ---- v1 fields ----
    add!("logr", "log r [R_sun] (half-mass radius of zone)", _l10.(rc ./ R_SUN))
    add!("logm", "log m [M_sun] (enclosed, cell centre)", _l10.(mc ./ M_SUN))
    add!("logrho", "log rho [g cm^-3]", _l10.(ρ))
    add!("logT", "log T_gas [K]", _l10.(T))
    add!("logTrad", "log T_rad = (sum_g E_g / a)^1/4 [K] (grey-equivalent radiation temperature)", _l10.((max.(Etot, 0.0) ./ A_RAD) .^ 0.25))
    add!("u", "u [km/s]", _avg(st.u) ./ 1e5)
    add!("L", "L [L_sun] = 4 pi r^2 sum_g F_g (radiative luminosity, interface values averaged onto the cells)", Lrad_c)
    xc(i) = size(st.x_chem, 1) >= i ? st.x_chem[i, :] : nanv
    add!("xHp", "x(H+) per H nucleus", xc(I_HP))
    add!("xH2", "Fraction of H nuclei bound in H₂ = 2 n(H₂) / n_H,tot", xc(I_H2))
    add!("logxHm", "log x(H-) = log n(H-)/n_H,tot (algebraic steady state of the network)",
         has(:nHm) ? _l10.(sink[:nHm] ./ sink[:nH_tot]) : nanv)
    add!("logtau", "log tau_R: grey Rosseland optical depth (multigroup Rosseland mean, radiative only), integrated inwards from the outer mesh boundary", _l10.(τRc))
    Γ = [kapR[k] * Lrad_c[k] * L_SUN / (4π * G_NEWTON * mc[k] * C_LIGHT) for k in 1:n]
    add!("Gamma", "kappa_R L / 4 pi G m c (kappa_R: grey Rosseland, radiative only)", Γ)
    add!("FcE", "sum_g F_g / (c sum_g E_g)", _avg(Ftot) ./ (C_LIGHT .* Etot))
    add!("logkap", "log kappa_R [cm^2 g^-1] (multigroup Rosseland mean of the group extinctions, radiative only)", _l10.(kapR))
    kP = nanv
    if has(:kap_P)
        b = zeros(ng); kP = zeros(n)
        for k in 1:n
            planck_group_fracs!(b, T[k], ng, cfg.radiation.edges_ev)
            kP[k] = sum(b[g] * sink[:kap_P][g, k] for g in 1:ng)
        end
    end
    add!("logkapP", "log kappa_P [cm^2 g^-1] (Planck mean = sum_g b_g(T) kappa_P,g)", _l10.(kP))
    ρi = [ρ[clamp(j, 1, n)] for j in 1:nb]
    md = -A .* ρi .* st.u .* YR_S ./ M_SUN
    add!("Mdot", "Mdot = -4 pi r^2 rho u [M_sun/yr] (rho of the zone outside the interface)", _avg(md))
    add!("logr_o", "log r of the zone's outer interface [R_sun]", _l10.(r[2:nb] ./ R_SUN))
    add!("logm_o", "log m at the zone's outer interface [M_sun]", _l10.(m[2:nb] ./ M_SUN))
    # mass fractions X = A Y of the nuclei of the v2 network (19 species; C = 12C, N = 14N, O = 16O)
    hasY = st.nnuc == NNUC_NS
    X(syms) = hasY ? [sum(NUC_AA[NUC_IDX[q]] * st.Y_nuc[NUC_IDX[q], k] for q in syms) for k in 1:n] : nanv
    add!("logXH", "log mass fraction of 1H nuclei", _l10.(X((:p,))))
    add!("logXD", "log mass fraction of D", _l10.(X((:d,))))
    add!("logXHe3", "log mass fraction of 3He", _l10.(X((:he3,))))
    add!("logXHe4", "log mass fraction of 4He", _l10.(X((:he4,))))
    add!("logXC", "log mass fraction of C (12C; the v2 network has no 13C)", _l10.(X((:c12,))))
    add!("logXN", "log mass fraction of N (14N; the v2 network has no 13N/15N)", _l10.(X((:n14,))))
    add!("logXO", "log mass fraction of O (16O; the v2 network has no 15O/17O/18O)", _l10.(X((:o16,))))

    # ---- stored species and ionisation ----
    add!("xHep", "x(He+) per He nucleus", xc(I_HEP))
    add!("xHepp", "x(He++) per He nucleus", xc(I_HEPP))
    add!("xDp", "x(D+) per D nucleus", size(st.x_chem, 1) >= I_DP ? st.x_chem[I_DP, :] : nanv)
    add!("xHD", "x(HD) per D nucleus", size(st.x_chem, 1) >= I_HD ? st.x_chem[I_HD, :] : nanv)
    add!("logne", "log n_e [cm^-3]", has(:ne) ? _l10.(sink[:ne]) : nanv)

    # ---- conduction ----
    kc = has(:kcond) ? sink[:kcond] : nanv
    add!("logkapcond", "log kappa_cond [cm^2 g^-1] (Cassisi et al. 2007 electron-conduction opacity)", _l10.(kc))
    add!("KcKr", "K_cond/K_rad = kappa_R / kappa_cond (conductivity ratio; both K = 16 sigma T^3/(3 rho kappa); 0 where the conduction table gives no conduction)",
         [kapR[k] * inv_kappa_cond(kc[k]) for k in 1:n])
    ltdc = cfg.convection.enabled && L.iw > 0
    # Difference the face powers in cgs before averaging or compressing
    # the luminosities for display. Positive convergence heats the gas.
    conv_power = has(:F_conv) ? A .* sink[:F_conv] : fill(NaN, nb)
    Lcv = conv_power ./ L_SUN
    _add_convective_heat!(add!, ltdc ? conv_power : nothing, old.dm)
    Lcd = has(:F_cond) ? A .* sink[:F_cond] ./ L_SUN : fill(NaN, nb)
    add!("L_conv", "L_conv [L_sun] = 4 pi r^2 F_conv (TDC enthalpy flux)", _avg(Lcv))
    add!("L_cond", "L_cond [L_sun] = 4 pi r^2 F_cond (electron conduction)", _avg(Lcd))

    # ---- multigroup ----
    τg = Vector{Vector{Float64}}(undef, ng)
    for g in 1:ng
        gn = _group_name(g)
        Eg = st.E[g, :]
        add!("logE_$g", "log E_$g [erg cm^-3] radiation energy density of group $g ($gn)", _l10.(Eg))
        _add_face_columns!(add!, st, g, Eg, gn)
        add!("logTrad_$g", "log T_rad,$g [K] = (E_$g / a)^1/4: temperature of the full-spectrum blackbody with the energy density of group $g ($gn)", _l10.((max.(Eg, 0.0) ./ A_RAD) .^ 0.25))
        add!("L_$g", "L_$g [L_sun] = 4 pi r^2 F_$g (group $g ($gn), interface values averaged onto the cells)", _avg(A .* st.F[g, :] ./ L_SUN))
        add!("f_$g", "Eddington factor f_$g = P_$g/E_$g of group $g ($gn), Bezier VEF closure of the residual", has(:f_edd) ? sink[:f_edd][g, :] : nanv)
        chig = has(:chi_m) ? sink[:chi_m][g, :] : nanv
        add!("logkap_$g", "log chi_$g [cm^2 g^-1] total extinction (absorption + scattering) of group $g ($gn)", _l10.(chig))
        add!("logkapP_$g", "log kappa_P,$g [cm^2 g^-1] Planck absorption of group $g ($gn)", _l10.(has(:kap_P) ? sink[:kap_P][g, :] : nanv))
        τg[g] = _tau_interfaces(chig .* ρ, r)
        add!("logtau_$g", "log tau_$g: optical depth of group $g ($gn), total extinction, integrated inwards from the outer mesh boundary", _l10.(_avg(τg[g])))
    end

    # ---- convection (TDC) ----
    FcL = [(isfinite(Lcv[j]) ? Lcv[j] / (Lrad[j] + Lcv[j]) : NaN) for j in 1:nb]
    pg = has(:p_gas) ? sink[:p_gas] : nanv
    add!("cv_w", "TDC: turbulent velocity w at the interface [km/s], averaged onto the cells", ltdc ? _avg(st.w) ./ 1e5 : nanv)
    add!("cv_PtP", "TDC: P_turb / p_gas of the zone (P_turb = TDC turbulent pressure, p_gas = zone EOS pressure)", ltdc && has(:P_turb) ? sink[:P_turb] ./ pg : nanv)
    add!("cv_Dmix", "Species diffusivity [cm²/s], averaged from faces. D = α_D ℓ w_eff / 3 with w_eff = w² / √(w² + (10⁻⁵ c_s)²) for w > 0 and zero otherwise.", has(:D_if) && ltdc ? _avg(sink[:D_if]) : nanv)
    add!("cv_Q", "Turbulent exchange Q_gas [erg/s] per shell, positive into gas. Snapshot evaluation excludes the time increment.", has(:Q_gas) && ltdc ? sink[:Q_gas] : nanv)
    add!("cv_lmix", "TDC: mixing length l = alpha_MLT H_P [R_sun] (interface, averaged)", has(:ell_if) ? _avg(sink[:ell_if]) ./ R_SUN : nanv)
    add!("cv_sup", "TDC: blob superadiabaticity sup (interface, averaged)", has(:sup_if) ? _avg(sink[:sup_if]) : nanv)
    add!("cv_Fconv_Ftot", "F_conv/(F_rad+F_conv), as used (TDC flux over radiative + TDC flux)", _nanavg(FcL))
    add!("cv_mach", "|u|/c_s of the zone (c_s: zone EOS sound speed used by the residual)", has(:cs) ? abs.(_avg(st.u)) ./ sink[:cs] : nanv)
    add!("cv_gam1", "TDC: Gamma_1 of the zone (linear-response thermodynamics of the TDC block)", has(:gam1) ? sink[:gam1] : nanv)
    add!("cv_delta", "TDC: delta = -dlnrho/dlnT|_P of the zone (TDC block)", has(:delta) ? sink[:delta] : nanv)

    for (key, label) in (
        (:gravity, "gravity including any external halo"),
        (:pressure, "gas plus turbulent pressure gradient"),
        (:radiation, "radiation force from group fluxes"),
        (:viscosity, "artificial viscosity"),
        (:advection, "advected momentum flux convergence"),
        (:net, "net instantaneous momentum RHS including transport, before Float32 rounding"))
        add!("mom_$key", "$label [cm s^-2] at zone outer face, outward positive, per dual cell mass",
             sink[:momentum][key])
    end

    has(:h2_sources) && _add_rate_columns!(add!,_h2_sources(sink))

    # ---- scalars ----
    sn = String[]; sv = Float64[]
    adds!(k, v) = (push!(sn, k); push!(sv, Float64(v)); nothing)
    surface = surfaces(st, cfg)
    kph = _photo(τR)
    Lph = kph == 0 ? NaN : Lrad[kph]
    Teff = (kph == 0 || !(Lph > 0)) ? NaN : (Lph * L_SUN / (A[kph] * SIGMA_SB))^0.25
    j4 = findfirst(>=(1e4 * R_SUN), r)
    adds!("step", st.step); adds!("t_yr", st.time / YR_S); adds!("dt_s", st.dt)
    adds!("logn_c", _l10(ρ[1] / M_H)); adds!("T_c", T[1])
    # Stable aliases for legacy Explorer clients.
    adds!("M_star", surface.M_hydrostatic); adds!("R_star", surface.R_hydrostatic)
    for key in keys(surface)
        adds!(string(key), surface[key])
    end
    adds!("r_ph", kph == 0 ? NaN : r[kph] / R_SUN); adds!("T_eff_lum", Teff); adds!("L_ph", Lph)
    adds!("Mdot_1e4", j4 === nothing ? NaN : md[j4]); adds!("u_min", minimum(st.u) / 1e5)
    dm = has(:dm) ? sink[:dm] : nanv
    Ln = has(:eps_nuc) ? sum(sink[:eps_nuc] .* dm) / L_SUN : NaN
    pr = has(:eps_proc) ? [sum(sink[:eps_proc][p, :] .* dm) / L_SUN for p in 1:9] : fill(NaN, 9)
    adds!("L_nuc", Ln)
    adds!("L_pp", pr[1]); adds!("L_D", pr[2]); adds!("L_He3", pr[3] + pr[4]); adds!("L_CNO", pr[5])
    adds!("L_3a", pr[6] + pr[7]); adds!("L_heavy", pr[8] + pr[9])
    adds!("nz", n); adds!("time_s", st.time)
    adds!("time_lo_s", st.time_lo)
    adds!("L_conv_ph", kph == 0 ? NaN : Lcv[kph]); adds!("L_cond_ph", kph == 0 ? NaN : Lcd[kph])
    for g in 1:ng
        kg = _photo(τg[g])
        adds!("r_ph_$g", kg == 0 ? NaN : r[kg] / R_SUN)
        adds!("L_ph_$g", kg == 0 ? NaN : A[kg] * st.F[g, kg] / L_SUN)
    end
    if lines !== nothing
        ws = lines.ws
        volume = sink[:h2_volume]
        loss = sink[:h2_loss]
        divergence = diff(ws.luminosity) ./ volume
        ortho = vec(sum(view(st.h2_pops,lines.tables.model.ortho_idx,:);dims=1))
        add!("h2_line_net","Coupled H₂ gas loss after continuum return [erg cm⁻³ s⁻¹]",loss)
        add!("h2_absorbed","Excess H₂ line power absorbed by continuum [erg cm⁻³ s⁻¹]. Each line uses the extinction and emissivity of its own radiation group.",ws.Λ_cont)
        add!("h2_div","Endpoint H₂ luminosity difference per shell volume [erg cm⁻³ s⁻¹]",divergence)
        add!("h2_ortho","Fraction of H₂ in odd J levels",ortho)
        add!("h2_L","Endpoint net outward H₂ line luminosity at outer face [L☉]",ws.luminosity[2:end] ./ L_SUN)
        adds!("h2_escape",last(ws.luminosity))
        scale = sum(abs,ws.Λ_net .* volume)
        adds!("h2_closure",scale > 0 ? sum(abs,loss .* volume .- diff(ws.luminosity))/scale : NaN)
    end
    ltdc && _add_parcel_fields!(add!, st.w, cfg.convection.alpha_mlt, sink)
    hasY && add!("baryon_error", "Signed nuclear mass fraction sum minus one (Σ AᵢYᵢ − 1). All network species summed in Float64 before export. Positive means excess. Includes any initial offset.",
                 [_baryon_error(st.Y_nuc,k) for k in 1:n])
    if cfg.mesh.mode == :eulerian && !cfg.hydro.hydrostatic
        mom = sink[:momentum]
        add!("mom_mass_term", "Mass correction −(u/M) dM/dt at the fixed outer face [cm s^-2]. M is half the sum of adjacent shell masses.", mom.mass_term)
        add!("mom_du_dt", "Instantaneous velocity rate at the fixed outer face [cm s^-2], outward positive. Momentum rate per mass plus mass correction before Float32 rounding.", mom.net .+ mom.mass_term)
    end
    return ExplorerFrameData(F, sn, sv)
end

# Neumaier summation includes the subtraction, preserving trace contributions
# even when a rounded sum of the dominant species would already equal one.
function _baryon_error(Y,k)
    total, correction = -1.0, 0.0
    for i in eachindex(NUC_AA)
        x = NUC_AA[i]*Y[i,k]
        t = total+x
        correction += abs(total)>=abs(x) ? (total-t)+x : (x-t)+total
        total = t
    end
    total+correction
end

function _add_parcel_fields!(add!, speed, alpha, sink)
    # Align with the momentum columns and the independent checkpoint
    # replay. Zone k owns face k+1. No parcel crosses the surface.
    n = length(speed)-1
    labels = (
        theta="Linear parcel temperature excess ΔT/T at the outer face including eddy losses.",
        deficit="Linear density deficit −Δρ/ρ at the outer face. Positive means lighter. Values near unity challenge the linear approximation.",
        drive="Driving contribution to the outer face density deficit before radiative loss.",
        loss="Radiative loss subtracted from the outer face density deficit.",
        speed="Turbulent speed at the outer face [cm/s].",
        flux="Convective heat flux at the outer face [erg cm⁻² s⁻¹], positive outwards.",
        buoyancy="Local buoyancy acceleration at the outer face [cm s⁻²] before drag and transport.",
        renewal="Outer face crossing rate 2w/ℓ [s⁻¹] for the half mixing length.",
        radiative="Outer face radiative relaxation rate 4Ua/ℓ [s⁻¹] from the steady mixing-length relation.")
    columns = map(_ -> fill(NaN,n),labels)
    for k in 1:n-1
        j = k+1
        columns.speed[k] = speed[j]
        columns.flux[k] = sink[:F_conv][j]
        iszero(sink[:has_g][j]) && continue
        δ = (sink[:delta][k]+sink[:delta][j])/2
        terms = parcel_terms(speed[j],sink[:a_if][j],sink[:U_if][j],
                             sink[:sup_if][j],sink[:ell_if][j],δ,alpha)
        for name in keys(terms)
            columns[name][k] = terms[name]
        end
    end
    for name in keys(labels)
        add!("parcel_"*String(name),labels[name],columns[name])
    end
end

function _add_convective_heat!(add!, conv_power, dm)
    add!("cv_heat", "Convective heating [erg g⁻¹ s⁻¹], inner minus outer enthalpy power per shell mass at the snapshot",
         isnothing(conv_power) ? fill(NaN, length(dm)) : -diff(conv_power) ./ dm)
end

_group_name(g) = g <= length(GROUP_NAMES) ? GROUP_NAMES[g] : "g$g"

function _add_face_columns!(add!, st, g, Eg, gn)
    # Use the unaveraged flux on each shell's outer face. A comparison
    # with both neighbours is defined only on the interior faces.
    # Keep logarithms so even weak UV signals survive Float32 export.
    logFc = _l10.(abs.(st.F[g, 2:end]) ./ C_LIGHT)
    ratio = fill(NaN, st.nz)
    for k in 1:st.nz-1
        ratio[k] = logFc[k] - _l10(max(Eg[k], Eg[k+1]))
    end
    add!("logFc_$g", "log |F_$g|/c [erg cm^-3] on each shell's outer face for group $g ($gn). Zero flux omitted.", logFc)
    add!("logFratio_$g", "log |F_$g|/(c max adjacent E) for group $g ($gn). Staggered grid check only. Zero flux and outer boundary omitted.", ratio)
end

# Use the same fields for live diagnostics and offline rate reconstruction.
function _h2_sources(sink)
    fields = Tuple{String,String,Vector{Float64}}[]
    add!(k,d,v) = push!(fields,(k,d,v))
    rates = sink[:h2_sources]
    for (key,label) in ((:hm,"H⁻ channel"),(:ion,"H₂⁺ channel"),
                        (:neutral,"three-body formation with neutral colliders and reverse dissociation"),
                        (:electron,"electron-impact dissociation and reverse recombination"),
                        (:lw,"Lyman–Werner dissociation and reverse production"),
                        (:hd,"H₂ exchange with D and D⁺ producing or destroying HD"))
        add!("h2_rate_$key","Net H₂ formation via $label [molecules cm⁻³ s⁻¹]",
             getproperty.(rates,key))
    end
    add!("h2_rate_net","Net local chemical H₂ formation, excluding transport [molecules cm⁻³ s⁻¹]",
         0.5 .* sink[:nH_tot] .* sink[:dxH2_dt])
    fields
end

# The standard recorder stores Float32 columns. A rate of 1e-69 is
# physically distinct from zero. Store a signed fraction and integral
# binary exponent so the display retains the range of the calculation.
function _add_rate_columns!(add!,fields)
    for (key,desc,values) in fields
        parts = frexp.(values)
        add!("frac_$key","Binary fraction of $desc",first.(parts))
        add!("exp2_$key","Binary exponent of $key",Float64.(last.(parts)))
    end
end

# ---------------------------------------------------------------------------------------------------------------
# Writer (one code path for the live recorder and the checkpoint exporter)
# ---------------------------------------------------------------------------------------------------------------
struct FrameMeta
    n::Int
    off::Int
    s::Vector{Float64}
end

mutable struct ExplorerRecorder
    dir::String
    keys::Vector{String}
    descs::Vector{String}
    scal::Vector{String}
    frames::Vector{FrameMeta}
    sink::Dict{Symbol,Any}
end

_jstr(s) = "\"" * replace(replace(s, "\\" => "\\\\"), "\"" => "\\\"") * "\""
_js(v) = isfinite(v) ? string(v) : "null"

function _atomic_write(path, f)
    tmp = path * ".tmp"
    open(tmp, "w") do io
        f(io)
    end
    Base.Filesystem.rename(tmp, path)
end

function _write_index!(rec::ExplorerRecorder)
    _atomic_write(joinpath(rec.dir, "frames.json"), io -> begin
        print(io, "{\"fields\":[", join(("[$(_jstr(k)),$(_jstr(d))]" for (k, d) in zip(rec.keys, rec.descs)), ","),
              "],\"scalars\":[", join((_jstr(s) for s in rec.scal), ","), "],")
        print(io, "\"frames\":[", join(("{\"n\":$(f.n),\"off\":$(f.off),\"s\":[" * join(_js.(f.s), ",") * "]}" for f in rec.frames), ","))
        print(io, "]}")
    end)
    _atomic_write(joinpath(rec.dir, "track.csv"), io -> begin
        println(io, join(rec.scal, ","))
        for f in rec.frames
            println(io, join((isfinite(v) ? string(v) : "NaN" for v in f.s), ","))
        end
    end)
    return nothing
end

"""Parse a `frames.json` written by `_write_index!` (fixed format; no general JSON parser needed)."""
function _read_index(path)
    txt = read(path, String)
    fm = match(r"\"fields\":\[(.*?)\],\"scalars\":\[(.*?)\],\"frames\":\[(.*)\]\}\s*$"s, txt)
    fm === nothing && error("unrecognised frames.json: $path")
    unesc(s) = replace(replace(s, "\\\"" => "\""), "\\\\" => "\\")
    fl = [(unesc(String(a.captures[1])), unesc(String(a.captures[2]))) for a in eachmatch(r"\[\"((?:[^\"\\]|\\.)*)\",\"((?:[^\"\\]|\\.)*)\"\]", fm.captures[1])]
    sc = [unesc(String(a.captures[1])) for a in eachmatch(r"\"((?:[^\"\\]|\\.)*)\"", fm.captures[2])]
    fr = FrameMeta[]
    for a in eachmatch(r"\{\"n\":(\d+),\"off\":(\d+),\"s\":\[([^\]]*)\]\}", fm.captures[3])
        s = [x == "null" ? NaN : parse(Float64, x) for x in split(a.captures[3], ",")]
        push!(fr, FrameMeta(parse(Int, a.captures[1]), parse(Int, a.captures[2]), s))
    end
    return first.(fl), last.(fl), sc, fr
end

"""
    recorder_open(dir; restart_step = nothing, fresh = false) -> ExplorerRecorder

Open (or create) the export directory `dir`.  With `fresh = true` any previous `frames.*`/`track.csv` are removed.
With `restart_step = S` (restart of a run from the checkpoint of step S) all frames and `perf.csv` rows with step > S are
dropped first (and `frames.f32` truncated to the kept frames), so a restarted run never has duplicate or out-of-order frames.
A frame count/size mismatch between `frames.json` and `frames.f32` (crash between the two writes) also drops the tail.
"""
function recorder_open(dir::AbstractString; restart_step::Union{Nothing,Int} = nothing, fresh::Bool = false)
    mkpath(dir)
    fjson = joinpath(dir, "frames.json"); ff32 = joinpath(dir, "frames.f32")
    if fresh
        for f in ("frames.json", "frames.f32", "track.csv"); rm(joinpath(dir, f); force = true); end
    end
    rec = ExplorerRecorder(String(dir), String[], String[], String[], FrameMeta[], Dict{Symbol,Any}())
    if isfile(fjson) && isfile(ff32)
        keys, descs, scal, frames = _read_index(fjson)
        istep = findfirst(==("step"), scal)
        nf = length(keys)
        fsize = filesize(ff32)
        keep = 0
        for (i, f) in enumerate(frames)
            f.off + 4 * f.n * nf <= fsize || break
            restart_step !== nothing && istep !== nothing && f.s[istep] > restart_step && break
            keep = i
        end
        rec.keys = keys; rec.descs = descs; rec.scal = scal; rec.frames = frames[1:keep]
        newsize = keep == 0 ? 0 : rec.frames[end].off + 4 * rec.frames[end].n * nf
        if newsize != fsize
            open(ff32, "r+") do io; truncate(io, newsize); end
        end
        keep != length(frames) && _write_index!(rec)
    elseif isfile(fjson) || isfile(ff32) || isfile(joinpath(dir, "track.csv"))
        error("Incomplete explorer export at $dir. Preserve it and rebuild in a fresh directory.")
    end
    if restart_step !== nothing
        fp = joinpath(dir, "perf.csv")
        if isfile(fp)
            lines = readlines(fp)
            kept = String[lines[1]]
            for l in @view lines[2:end]
                p = findfirst(',', l)
                p === nothing && continue
                s = tryparse(Int, l[1:p-1])
                (s !== nothing && s <= restart_step) && push!(kept, l)
            end
            length(kept) != length(lines) && _atomic_write(fp, io -> foreach(l -> println(io, l), kept))
        end
    end
    return rec
end

"""Append one frame (schema fixed by the first frame) and rewrite the index atomically."""
function record_frame!(rec::ExplorerRecorder, st::SimState, cfg::TitanConfig; bc::BoundarySpec, L::EqLayout = EqLayout(cfg), frame=nothing)
    fd = frame === nothing ? explorer_frame(st, cfg; bc, L, sink = rec.sink) : frame
    # Legacy files can lack whole trailing diagnostics. Keep their stride
    # and require an exact match of every original field and label below.
    fields = fd.fields
    if !isempty(rec.frames) && length(fields)>length(rec.keys)
        suffix = [f[1] for f in fields[length(rec.keys)+1:end]]
        if suffix in (["baryon_error"], ["mom_mass_term","mom_du_dt"],
                      ["baryon_error","mom_mass_term","mom_du_dt"])
            fields = fields[1:length(rec.keys)]
        end
    end
    keys = [f[1] for f in fields]
    if !isempty(rec.frames)
        keys == rec.keys && fd.scal_names == rec.scal && [f[2] for f in fields] == rec.descs ||
            error("Explorer schema changed. Start a new export, preserving $(rec.dir).")
        st.step > rec.frames[end].s[1] || error("Explorer steps must increase. Reopen at the restart step.")
    end
    if isempty(rec.frames)
        rec.keys = keys; rec.descs = [f[2] for f in fields]; rec.scal = fd.scal_names
        rm(joinpath(rec.dir, "frames.f32"); force = true)
    end
    n = st.nz
    buf = Vector{Float32}(undef, n * length(fields))
    for (i, f) in enumerate(fields)
        length(f[3]) == n || error("explorer field $(f[1]) has length $(length(f[3])) != nz = $n")
        buf[(i-1)*n+1:i*n] .= (x -> (y = Float32(x); isfinite(y) ? y : Float32(NaN))).(f[3])   # non-finite -> NaN
    end
    ff32 = joinpath(rec.dir, "frames.f32")
    off = isempty(rec.frames) ? 0 : rec.frames[end].off + 4 * rec.frames[end].n * length(rec.keys)
    open(ff32, isfile(ff32) ? "r+" : "w") do io        # r+: positioned write at the exact offset (drops any stale tail)
        seek(io, off)
        write(io, buf)
        truncate(io, off + 4 * length(buf))
    end
    push!(rec.frames, FrameMeta(n, off, fd.scalars))
    _write_index!(rec)
    return rec
end

const PERF_HEADER = "step,t_s,dt_s,wall_s,mode,newton_iters,err_est,rej_newton,rej_err,rho_c,T_c,time_lo_s"

"""Append one row to `perf.csv` (one per accepted step)."""
function append_perf!(rec::ExplorerRecorder, step, t, dt, wall, mode, nit, err, rejN, rejE, rho_c, T_c, lo)
    fp = joinpath(rec.dir, "perf.csv")
    new = !isfile(fp)
    open(fp, "a") do io
        new && println(io, PERF_HEADER)
        @printf(io, "%d,%.17g,%.17g,%.4g,%s,%d,%.17g,%d,%d,%.8g,%.8g,%.17g\n", step, t, dt, wall, mode, nit, err, rejN, rejE, rho_c, T_c, lo)
    end
    return nothing
end

"""
    record_step!(rec, st, cfg, res, wall, rejN, rejE; bc, L, snap_every, log = println)

Per accepted step hook of the production driver: one `perf.csv` row, and every `snap_every` steps one frame.  A failing frame is
logged (`RECERR`) and swallowed: recording is write-only and must never stop a run.
"""
function record_step!(rec::ExplorerRecorder, st::SimState, cfg::TitanConfig, res, wall, rejN, rejE;
                       bc::BoundarySpec, L::EqLayout = EqLayout(cfg), snap_every::Int = 10, log = println)
    try
        append_perf!(rec, st.step, st.time, res.dt_used, wall, res.mode, res.niters, res.err_est, rejN, rejE, st.rho[1], st.T[1], st.time_lo)
        snap_every > 0 && st.step % snap_every == 0 && record_frame!(rec, st, cfg; bc, L)
    catch e
        log(@sprintf("RECERR step=%d %s", st.step, sprint(showerror, e)))
    end
    return nothing
end

"""
    export_checkpoint_dir(files, outdir, bc; on_error = ...) -> (nframes, nskipped)

Build `outdir/{frames.f32,frames.json,track.csv}` from checkpoint files through the same frame function and writer as the live
recorder.  `files` are read-only; a file that fails to load or to frame is skipped (reported through `on_error(file, exception)`).
"""
function export_checkpoint_dir(files, outdir, bc_for; lines = nothing, load = nothing, on_error = (f, e) -> @warn("skipping checkpoint $f: $(sprint(showerror, e))"))
    mkdir(outdir)  # exclusive creation, never clear a live export
    rec = recorder_open(outdir)
    nok = 0; nskip = 0
    for f in files
        try
            st, cfg = load(f)
            bc = bc_for(st,cfg)
            frame = explorer_frame(st,cfg;bc,lines)
            record_frame!(rec, st, cfg; bc,frame)
            nok += 1
        catch e
            on_error(f, e); nskip += 1
        end
    end
    return (nok, nskip)
end

end # module ExplorerFrame
