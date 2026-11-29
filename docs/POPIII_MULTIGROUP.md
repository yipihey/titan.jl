# Implicit multigroup radiation for the Pop III protostar (`MGROUPS`)

Branch `multigroup` (from `popiii-s6` 43269f6), 16 Nov 2026. Code: julia/MGRad.jl (included into TitanResidFast: unknowns, rows,
Newton hooks, Planck group fractions), julia/MGOpac.jl (included into PopIIIMaterial: group-opacity ratios, group photo-rates),
julia/G2Opacity.jl (`group_fast`, `group_index`), hooks in TitanResidFast.residual!, Trbdf2.jl, TitanFortran.jl (meqn), popiii_m2c.jl
(`mg_install!`, checkpoint, `mg_record`). Unit test julia/mg_test.jl. Test runs `D/t_mg1N`, D = /zpool/nvme/data/tabel_scratch/titan_popiii/runs,
from `git archive` trees in /zpool/nvme/data/tabel_scratch/titan_popiii/mg_trees, restarts of copies of z100mm's checkpoint.

Status of this note: §1–§9 are the design; §10 is what the first coupled prototype (stage 1) implements and what it measured; §11 the
plan of the remaining stages. Where a section says "stage 1", the prototype does exactly that; everything else is design.

Current state (17 Nov 2026, branch `mg2b`): §15–§17 Rayleigh/Raman scattering and stage 2b; §18 stage 2c (photo-rates and photo-heating
from the group fields inside the solve); §19 the switch audit: `MGROUPS` is the only switch, and the switches that §5–§14 name
(`MGVEF`, `MGSOLVER`, `MGMILNE`, `MGN2BF`, `MGMILNET`, `TIESMOOTH`) are history; §20 validation of the final configuration (bce234e): from a grey checkpoint after protostar formation the multigroup
run is as stable as grey and adds no energy error of its own; two gates are **not** met — the IonFS comparison (§20.3) and the run
from the initial conditions, which does not reach the protostar (§20.6).

## 1. Why, and what multigroup has to deliver

The run carries one radiation field (E_r, F_r) with the grey means κ_E (absorption), κ_P (emission) and χ (flux mean), and the
network's photo-processes are fed by patches that reconstruct a spectrum from that one field: STARLIGHT (J_ν = W B_ν(T_c), one colour
temperature and one dilution for every process), SLBLEND/SLEB (T_c from T_eff or T_r at τ + 2/3), SLWFLUX (W from the flux), LOCALJ (the
network's own photo-processes in that J_ν), SLIMP (W, T_c at the Newton iterate), SLSHIELD (one LW frequency, 12.87 eV, times a column
shielding fit), LYABB. Since the G2 material (docs/POPIII_G2_MATERIAL.md) the photosphere and envelope are network gas whose continuum
opacity is computed per frequency (G2OPAC=2, 484 nodes, exact AD), and the table is confined to the non-ideal interior: the grey means
are now a reduction of frequency-resolved information the code already has.

The photosphere is a transparency front about one photon mean free path thick: H⁻ and H bound–free opacity rise steeply with T, so
the IR (H⁻ free–free), the H⁻ bound–free band and the Balmer continuum leave from different depths. A grey field must put all of
them at one depth (the grey cliff of POPIII_SLABFLUX.md: one interface carries χ ratios of 1e3–1e5). Multigroup is the physical cure
of that cliff, and it is what the photo-rates need: H⁻ photodetachment (≥ 0.755 eV), H(n = 2) photoionisation (≥ 3.40 eV),
Lyman–Werner dissociation (11.2–13.6 eV), H, He, He⁺ photoionisation (≥ 13.6, 24.6, 54.4 eV) each see their own band, transported
through the absorbers that matter for that band, photon-conserving.

Requirements (the stack's, docs/POPIII_STACK.md): fully implicit (the radiation is a Newton unknown with exact derivatives, as the grey
field is now), TR-BDF2 with its error estimate, ~100 zones, stable over very long runs; bit-identical when off.

## 2. Group structure

Edges are the code's own thresholds (MGOpac.jl `mg_thresholds`, all from constants in the code, none from memory):

| edge | value [eV] | source in the code | why an edge here |
|---|---|---|---|
| H⁻ photodetachment threshold | 0.7551 | λ₀ = 1.6419 μm, ContinuumOpacity.σ_Hm_bf (John 1988, 1988A&A...193..189J; zero for λ ≥ λ₀) | below it only free–free (H⁻ ff, H⁺ ff), CIA, Rayleigh: the IR group; above it H⁻ bound–free dominates the photosphere |
| H n = 3 (Paschen) edge | 1.511 | χ_H/9, Z0Physics.χH | (8-group set) H(n=3) bound–free in thick layers |
| H n = 2 (Balmer) edge | 3.400 | χ_H/4 | H(n = 2) photoionisation of the three-level atom (β), Balmer continuum |
| Lyman–Werner band, lower end | 11.2 | the RADGROUPS trial's band (912–1107 Å, Draine & Bertoldi 1996, 1996ApJ...468..269D) | H₂ dissociation by line absorption (the code's rate is normalised at 12.87 eV, Abel et al. 1997, 1997NewA....2..181A) |
| H ionisation | 13.598 | Z0Physics.χH (the G2 continuum's threshold; ChemNet.χH = 13.598) | H(1s) bound–free |
| He I ionisation | 24.587 | Z0Physics.χHe1 = ChemNet.χHe1 (NIST ASD) | He I bound–free (Verner et al. 1996 in G2) |
| He II ionisation | 54.418 | Z0Physics.χHe2 = ChemNet.χHe2 | He⁺ bound–free |

Default sets (`MGROUPS=n`): 3 = IR | optical | ≥ 11.2 eV; **4 = IR | optical (H⁻ band, Balmer, Lyα) | LW | ionising** (stage 1);
6 = IR | H⁻ (0.755–3.40) | Balmer + Lyα (3.40–11.2) | LW | H I (13.6–24.6) | He (≥ 24.6); 7 = 6 with He I | He II split at 54.4;
8 = 7 with the H⁻ band split at the Paschen edge. `MGROUPS=e1,e2,…` gives any edge list in eV.

Lyα (10.2 eV = 3χ_H/4 from the code's E21) sits in the Balmer/optical group: it is pumped and scattered there and its energy comes
from the n = 2 cycle (LYABB, the three-level atom); a separate Lyα group needs line transfer (LyaTransfer, not grey) and is not a
continuum group. The 11.2 eV edge is a convention for the band, not a threshold of the continuum: the continuum between 11.2 and 13.6 eV
is small in network gas (no H⁻, which vanishes below 0.125 μm in σ_Hm_bf; H(n ≥ 2) bound–free, free–free, Thomson, capped Rayleigh), so
the LW group transports nearly freely until H₂ absorbs it (§6).

Group count: 6–8 groups resolve every process; 4 is the smallest set that separates the processes of the present stack (H⁻ and
three-level in one group since they use the same W in STARLIGHT now). The in-group spectral shape is the one assumption left: it is
B_ν(T_s) with T_s the local colour temperature (§4), so narrow groups at the thresholds are what makes the answer insensitive to it.

## 3. Equations per group

The grey rows of TitanResidFast (comoving frame, frequency-integrated moment equations, Mihalas & Mihalas 1984, 1984frh..book.....M;
TITAN's discretisation, Gehmeyr & Mihalas 1994, 1994PhyD...77..320G) are integrated over each group — the multigroup moment form of
Shestakov & Offner (2008, 2008JCoPh.227.2154S), Vaytet et al. (2011, 2011JQSRT.112.1323V), Zhang et al. (2013, 2013ApJS..204....7Z),
González et al. (2015, 2015A&A...578A..12G) — closed per group by a variable Eddington factor (Stone, Mihalas & Norman 1992,
1992ApJS...80..819S). Per steradian, zone k (volume ΔV_k), interface k, group g, θ-level quantities as the grey rows (MGRad `mg_rows!`):

* **energy** (zone): Δ(E_g ΔV)/Δt + r²F_g|_k^{k+1} + f_g E_g Δ(r²u) + (1 − 3f_g) E_g ½μ(u/r) ΔV
  + x_cap,g (c κ_E,g E_g − 4π κ_P,g B_g(T)) ρ ΔV + Q_g ΔV + advection of E_g/ρ with the step's mass fluxes = 0;
* **momentum** (interface): inertia (F_g/ρ̄ c²) + r²[q f_g E_g]_{k−1}^{k} (Auer sphericality form, VEF_SPH) + ½ r² (F_g/c²) Δu
  + ΔM χ̄_g F_g/c = 0, blended with the FLUXTIE closure F_g = h_g c E_g (donor-cell) where the group's depth from the outer boundary is small;
* **outer boundary**: F_g = c g_g E_g,s − π(2g_g + 1) I_cmb b_g(T_cmb) (E_g,s from the zone centre by the sphericality factor over the half zone);
* **inner boundary**: F_g = 0 at the regular centre; ghost rows as the grey ones.

B_g(T) = b_g(T) σT⁴/π, b_g the Planck fraction of the group: b_g = P(x_hi) − P(x_lo), P(x) = (15/π⁴)∫₀ˣ t³/(eᵗ − 1)dt, with the
Bernoulli series for x < 1 and the tail Σₙ e^{−nx}(x³/n + 3x²/n² + 6x/n³ + 6/n⁴) for x ≥ 1 (both differences of tails where the lower
edge has x ≥ 1, no cancellation), generic in the number type (MGRad `mg_bfrac`, the series of the RADGROUPS trial). Unit test: Σ b_g = 1
to 1e-16, against direct quadrature 2e-10, AD derivative against a 4th-order difference 1.6e-10. b_g is floored at 1e-200 (an energy of
1e-200 aT⁴: none) so that ln E_g stays finite where a group's Planck fraction underflows (the ionising groups at T ≲ 300 K).

**What the hydro sees.** The grey rows become E_r = Σ_g E_g (per zone) and F_r = Σ_g F_g (per interface and at the outer boundary):
algebraic rows that keep E_r, F_r as unknowns. Every term that reads E_r, F_r is then the group sum without change: the total-energy row
and the gas + radiation row (their flux r²F_r, the work f E_r ∇·u and (1 − 3f)E_r u/r), the radiation pressure f E_r of MLT and the
dual-energy switch, the formal solution (f, g, h), the Δt control. The gas–radiation exchange is not in those rows (it is internal to
gas + radiation), so the gas temperature follows from the total-energy row minus Σ_g of the group energy rows: energy is conserved by
construction, whatever the group opacities are. The one term that needs the groups is the **radiation force** on the gas,
Σ_g χ̄_g F_g/c in the momentum row instead of χ̄ F_r/c, and its work in the total-energy row needs nothing (that row has no force term:
the force is internal between gas and radiation momentum). With a group-dependent f_g (stage 2) the work terms become Σ_g f_g E_g.

Left out per group (as the RADGROUPS trial): the Doppler terms that move photons across group edges in compressing or expanding flow,
O(u/c) ≲ 3e-4 here (u ≲ 100 km/s, free fall onto the star); Vaytet et al. (2011) keep them. They matter only for narrow groups next to a strong edge in a fast flow.

## 4. Group opacities and emission from the network populations

*(Evaluation level: stages 1 and 2a evaluated the ratios below at the start of the step. Since stage 2b they are evaluated at the Newton iterate and the lagged path is deleted; §17. Lines per group: §17.)*

**Network zones** (the photosphere, the envelope, the precursor): the G2 continuum on the zone's own populations
(H, H⁻ from the network, n = 2 from the three-level atom, H₂, He, He⁺, He²⁺, e⁻; HM88 occupation probabilities; Gaunt factors;
dissolved levels; docs/POPIII_G2_MATERIAL.md §6.2) on the 484 nodes of G2OPAC=2, reduced per group with the weights of the grey means:

* κ_P,g = ∫_g α_P B_ν(T) / ∫_g B_ν(T) — emission (H⁻ in Saha with the zone's H and e⁻: the Kirchhoff–Milne emission of NLOPAC);
* κ_E,g = ∫_g α_E B_ν(T_w) / ∫_g B_ν(T_w) — absorption (the network's own H⁻), in-group spectrum of the absorbed light (T_w = T_c of the
  star light, NLOPACJ);
* χ_g = ∫_g ∂B_ν/∂T(T) / ∫_g α_ext⁻¹ ∂B_ν/∂T(T) — extinction (H bound–free and scattering included), the group's Rosseland-type flux mean.

With these weights Σ_g b_g(T) κ_P,g = κ_P, Σ_g b_g(T_w) κ_E,g = κ_E, Σ_g b'_g(T)/χ_g = 1/χ (b'_g the group fraction of ∂B/∂T) up to the
node quadrature: unit test 2 (four states from 1500 K molecular to 1.2e4 K ionised gas) 1.000–0.999 (κ_P, κ_E) and 1.0000–1.0071 (χ),
and the grey totals of `group_fast` equal `means_fast` bit for bit. The group means differ from the grey ones by large factors, which is
the point: in 5000 K photosphere gas κ_P,g/κ_P = 0.008 (IR) | 1.16 (optical) | 4e-9 (LW) | 1e-4 (ionising, without H(1s)), and the
H(1s) absorption of the ionising group is 2.5e6 cm² g⁻¹ against a grey κ_E of 0.11.

The in-group weights are those of the grey means at the gas T (emission, extinction) and T_w (absorption), so the identities hold at
every T; a group whose weight underflows (the ionising groups below ~300 K) is taken as grey (its Planck fraction is at the floor anyway).
Only the H(1s) absorption of the ionising groups uses the shape B_ν(max(T_w, 3000 K)) (MGTMIN), the star's light. (Stage 1 first floored
all in-group shapes at 3000 K: that broke Σ_g b_g κ_P,g = κ_P below 3000 K, and the 200–1100 K gas of the outer cloud over-emitted into
the optical group — 4.5 L☉ through the outer boundary after 400 steps with the grey f, 5e8 L☉ within 50 steps with per-group f (t_mg27).
Fixed in G2Opacity.group_fast; the stage-1 numbers of §10 are from before this fix, with the outer optical flux still ≤ 4.5 L☉.)

**Design: exact group opacities at the iterate.** κ_X,g(ρ, T, x) directly from the per-node kernels with Duals (G2OPAC=2 already does
this for the grey means at ~50 µs per call with a 2-partial Jacobian; a group reduction adds G accumulators to the same node loop).
**Stage 1 (prototype):** the run's grey means at the Newton iterate (exact AD, including the NLOIT LTE line calibration) times lagged
group ratios r_X,g = κ_X,g/κ_X from the start-of-step composition, κ_X,g = κ_X(iterate) r_X,g (PopIIIMaterial `mg_ratios!`, ~6 ms per step
at 100 zones). The ratios keep the run's calibration (lines in κ_R above 6300 K through NLOIT's LTE factor, OPAL/table where used) and
distribute it over the groups like the continuum; the T-dependence of the ratio is lagged by one step (Jacobian inexact in that piece only).

**Lines.** The table's κ_P above 6300 K is an LTE line Planck mean ×30–2000 over the continuum (G2 doc §7.3). With groups it would go
where the lines are: Lyα and Balmer lines in the optical/Balmer group, the Lyman series in the LW group. Stage 1 distributes it with the
continuum ratio (a limitation; most relevant in the 6300 K–5e4 K layer below the photosphere, which is thick in every group).

**Scattering.** χ_g includes Thomson and Rayleigh (Rayleigh capped at its 1300 Å value as in G2); κ_E, κ_P do not. The formal solution
(EDDSCAT) treats χ − κ_P as scattering; per group the same with χ_g, κ_P,g (stage 2).

**Table interior (non-ideal zones, w = 1 in G2BLEND; the HOT branch):** r_X,g = 1 — the grey field split by Planck fractions,
E_g → b_g(T) aT⁴ and F_g → −(c/3χρ)∂E_g/∂r = b'_g F_r in the diffusion limit: the groups sum exactly to TITAN's grey diffusion there
(the asymptotic diffusion limit of Larsen, Morel & Miller 1987, 1987JCoPh..69..283L, per group). The table has no frequency information
(OPAL κ_R, Z0 line κ_P); in the interior the radiation is thermalised and diffusive in every group, so nothing is lost.

## 5. Moment closure per group: VEF and the flux tie (SLABFLUX/SLABTIE)

* **Interface opacity:** χ̄_g = SLABFLUX's χ_n(χ_g,k−1, χ_g,k) (`sf_mean`, n = ∞ default; SUBZONE on top if set), else the harmonic mean
  — the slab argument of POPIII_SLABFLUX.md §2 holds per group (F_g constant across the dual cell, the exchange in the zone rows).
  The grey cliff can then split into G fronts at different interfaces (each group's χ_g ratio differs by up to 1e5 across the photosphere
  zone, e.g. χ_LW/χ = 0.14 below and 90–7e5 above it in t_mg14): the multigroup cure of the cliff; whether the group photospheres resolve
  it needs the per-group closure of stage 2a. **Stage 1: implemented** (`mg_theta!`).
* **Flux tie:** F_g = h_g c E_g with SLABTIE's donor h at the group's slab depth, `st_hdonor(h_FS, f, χ_g,k−1, χ_g,k, M₋, M₊)`.
  **Stage 1:** the grey formal solution's h and f with the group's χ_g in SLABTIE (the donor depth is per group).
* **Eddington factors f_g, g_g, h_g from a per-group formal solution** (TitanCore.eddfac! with the group's χ_g, κ_P,g, source
  (κ_P,g B_g + (χ_g − κ_P,g) c E_g/4π)/χ_g, boundary intensity I_cmb b_g): stage 2. Cost: G formal solutions per Newton iterate
  (VEFIMP). Where it matters: the thin layers where different groups have different photospheres (f_g → 1 in a group whose photosphere
  lies inside, while the grey f of the zone is still < 1/2).

**The two Newton-convergence fixes from the slab-flux work** (POPIII_SLABFLUX.md §4.5: 20–22 failures/100 steps with SLABFLUX+SLABTIE,
slow, not divergent, largest corrections in E_r and the front zone's species):

1. **Smooth the max(·, 0) kinks of the tie.** The donor-cell tie uses max(h_k−1, 0) E_k−1 + min(h_k, 0) E_k and SLABTIE's
   h = max(h_FS + h_slab(τ_i) − h_slab(a), 0). Replace max(h, 0) by the C¹ ramp s(h) = ½(h + √(h² + ε²)) − ε/2 with ε = 1e-3 (h is
   O(1/3) where it matters, O(1e-5) only deep in the photosphere where the tie weight is 0): s(0) = 0 (no inward light from the
   upwind side), ds/dh continuous through 0; the error against max is ≤ ε/2 · (ε/|h|) for |h| ≫ ε. Same in every group. A switch,
   evaluated per group, so it can be tested on the grey run first (`TIESMOOTH=ε`, stage 2).
2. **Exact derivatives of f, g, h.** Now f, g, h come from the formal solution of the iterate (VEFIMP) but are frozen inside the Jacobian
   (∂f/∂x is dense and was dropped: docs/PORTING_NOTES.md "Dropped term 1"), so the Newton contracts linearly where f depends strongly on
   the state (the photosphere: f from 1/3 to 1 across two zones). Two options:
   * **Jacobian-free Newton–Krylov** (Knoll & Keyes 2004, 2004JCoPh.193..357K): GMRES on J δ = −R with J v from a difference of the full
     residual including a fresh formal solution, J v ≈ [R(x + εv) − R(x)]/ε, preconditioned by the present banded AD Jacobian (f frozen).
     The preconditioned operator is I + (frozen-f error), whose spectrum clusters at 1 except for the few photosphere modes, so 2–5 Krylov
     iterations per Newton step are expected. Cost per Krylov iteration: one Float64 residual + one formal solution (at 100 zones a Float64
     residual is ~1/50–1/100 of the AD Jacobian assembly, the formal solution a few ms), i.e. ~10–20 % of a Newton iteration's present cost,
     and the convergence becomes quadratic again. The banded LU is reused (only its solve per Krylov step). Matches the code's structure:
     the matslv hook takes the preconditioned GMRES, everything else unchanged.
   * **Truncated local finite-difference derivatives of f, g, h** (∂f_j/∂y_k for |j − k| ≤ 2, by a coloured perturbation of y_k = χ_k, κ_P,k,
     E_k, T_k in groups of every 5th zone, 5 colours × 4 inputs = 20 formal solutions per Jacobian). This keeps the banded direct solve,
     but the truncation drops exactly the non-local part (f at the photosphere depends on the whole thin envelope through the rays), and the
     finite differences of a piecewise formal solution (limiter in `slopes!`, the μ-quadrature) are noisy.
   **Recommendation: JFNK with the banded Jacobian as preconditioner** (exact in the limit, no truncation, cheaper than 20 formal solutions
   per iteration). With groups it is the only affordable route to exact f_g, g_g, h_g (G formal solutions per J v product, against 20·G).
   Test plan: grey run first (z100mm restart, SLABFLUX + SLABTIE): Newton iterations per step and failures/100 against the 20–22 now.

## 6. Gas–radiation exchange per group, photo-rates and photo-heating from the group fields

**Exchange.** Per group, x_cap,g (c κ_E,g E_g − 4π κ_P,g B_g) ρ ΔV in the group's energy row (EXCAP per group: the factor
min(1, EXCAP/(c κ_E,g ρ Δt)) of the grey rows with the group's κ_E,g; same factor in absorption and emission, so the group conserves energy).
The gas gets −Σ_g of it through the total-energy row (§3).

**Photo-rates (stage 1).** In every lit network zone (starlight_setup `rates(k)`), each group has its own dilution

  W_g = c u_g / (4σT_c⁴ b_g(T_c)),  c u_g = c(E_g − E_cmb b_g(T_cmb))  (SLWFLUX: at least ½(F_g,k⁺ + F_g,k+1⁺)),

capped at 1 where the grey W is (SLBLEND), 1 in thermalised zones (τ ≥ 3), and the network sees J_ν = W_g B_ν(T_c) for ν in group g
(`mg_J`; T_c is now only the in-group shape). With W_g = W for every g this is today's field exactly. Rates: H⁻ photodetachment
(ChemNet.photorate of the piecewise J), the three-level β = W_Balmer β_2s(T_c) and P12 from the Lyα group's W, LW
k = 1.1e8 · 4π W_LW B_ν(12.87 eV, T_c) f_sh (the code's rate), and **new: H(1s) photoionisation**
k_1s = Σ_{g ≥ χ_H} W_g 4π ∫_g σ_1s(ν) B_ν(T_c)/(hν) dν (σ_1s the G2 cross section with its Gaunt factor) in lit, not deep, zones.
SLIMP: the iterate factor q = W(iterate)/W_start is taken from the H⁻-band group (`sl_qt_mg`: its E_g, F_g at the iterate), and scales
every star-light term of the coupled zone (one q per zone in this stage).

**Photo-heating** is not a separate term: the energy the group fields lose by absorption (c κ_E,g E_g, including the H(1s) part) goes to
the gas through the total-energy row, and the chemistry takes the ionisation/detachment energy from u (ChemNet's u includes the binding
energies). Photon conservation then requires that the absorption that heats is the absorption that ionises: for H(1s) the group's κ_1s
(absorption weighted with B_ν(T_c) over the same nodes, `group_fast` κ1s) and k_1s use the same cross section and in-group shape, so
c ρ κ_1s,g E_g = n_1s k_1s,g ⟨hν⟩_g in the steady state. Case B is kept: the network has no ground-state recombination, so the ionising
groups have no H(1s) recombination emission (on-the-spot), and H(1s) absorption is added only where H bound–free is not already in κ_E
(not in the deep zones of NLOHBFDEEP).

**What retires (design target, after stage 2):** STARLIGHT's single W and T_c for the photo-processes (W_g from the groups; T_c as the
in-group shape only, which narrow groups make irrelevant), SLWFLUX (the group flux is the group's dilution), LOCALJ (the network's own
photo-processes with the piecewise J_ν — stage 1 still uses LOCALJ's tabulated rates with the Balmer group's W, exact for 4 groups where
the H⁻ band, Balmer continuum and Lyα share one group, approximate for 6–8 groups), SLIMP (the group fields are Newton unknowns: the
rates become functions of E_g at the iterate, one factor per process instead of one per zone), SLSHIELD (below).

**LW self-shielding, photon-conserving (design).** The code's rate is k = k₀ f_sh(N_H₂, T) f_HI(N_HI) with the Wolcott-Green et al. (2011,
2011MNRAS.418..838W, eq. 10, α = 1.1) and Wolcott-Green & Haiman (2011, 2011MNRAS.412.2603W, eq. 13) fits on Sobolev-limited columns.
That is a column fit applied to a field that does not lose the photons. With a LW group the photons must be removed where they are
absorbed. The band-mean H₂ absorption opacity that reproduces the fit's attenuation along a column is
σ_eff(N) = −d ln f_sh/dN per H₂ (the local logarithmic slope of the shielding function: a beam through dN loses the fraction σ_eff dN), so

  κ_LW,H₂ = n_H₂ σ_eff(N_loc)/ρ   in the LW group's κ_E (absorption, no emission: the absorbed photons fluoresce mostly back into the
  band and the IR, a scattering-like part kept in the group, and a fraction p_d dissociates),

with N_loc the zone's own Sobolev column (the line saturation inside the zone; the attenuation over the flow then comes from the transport).
The dissociation rate per H₂ is then k = p_d c σ_eff E_LW / ⟨hν⟩_LW from the group field at the iterate, and f_sh is not applied a second
time. p_d follows from the thin limit: k(N → 0) must equal the code's unshielded k₀ = 1.1e8 · 4π J_ν(12.87 eV), which fixes p_d σ_eff(0) per
unit band energy density (p_d itself — 0.15 in the code's IonFS post-process, ionfs_post.jl `PD`, after Draine & Bertoldi 1996 — only sets
how much energy is fluorescence vs dissociation). The gas heat
per dissociation stays the code's 4.48 + 0.4 eV (lwheat!), now taken from the LW group (stage 1: from the optical group, with GASQ).
This is photon-conserving by construction and needs no column integration in the chemistry (the columns become local).

**H₂ line cooling** (H2Lines ALI/EP, LINEIMP at the iterate) stays as it is: the H₂ rovibrational lines are in the IR (≲ 1 eV) and are
transported by their own line transfer; their cooling enters the gas energy (cpL), not a group. Interplay: the line photons that escape
leave the domain; those absorbed by the continuum would belong to the IR group — the ALI does not hand them over (as now in the grey run).

## 7. Newton structure and cost

Unknowns per zone: r, x_me, ρ, u, T, E_r, F_r, x_H⁺, x_H₂ (9) + E_g, F_g (2G): neqn = 9 + 2G (13 for G = 2 … 25 for G = 8), meqn ≥ neqn
(TitanFortran sets it from MGROUPS). E_g are logarithmic variables (E_g = E_g,0 e^δ, positive; correction clamped to ±3 per iteration), F_g
linear with a per-interface nominal scale max(|F_g|, 1e-3 c Ē_g). The convergence measure includes |δ ln E_g| weighted by
E_g/(E_g + 1e-3 E_r) (a group that carries < 1e-3 of the field does not hold the Newton), the TR-BDF2 error norm likewise (with the grey
E floor). TR-BDF2's y* combination, save/restore and the filtered estimate carry E_g ΔV and the flux-row inertia of F_g like E_r, F_r
(Trbdf2.jl). The Jacobian is the analytic AD of the residual (5-colour stencil, ForwardDiff): the group rows are linear in E_g, F_g at
fixed (ρ, T, r, u), so their part is exact; the lagged ratios and the frozen f are the only inexact pieces.

Cost per Newton iteration (100 zones) has three parts: (a) the AD assembly — the Dual width is ncol × neqn (6 × 9 = 54 grey, 6 × 17 = 102
for G = 4, 6 × 25 = 150 for G = 8): the material sweep (EOS, NLOIT opacity, coupled chemistry lifted from cached local Jacobians) carries
all partials, so its cost grows ~linearly with neqn although the material does not depend on E_g (except through q); (b) the linear solve:
banded LU of n = neqn(N + 4) with bandwidth 3 neqn − 1, O(n·neqn²) = O(N neqn³), 1768 × 50 for G = 4 (pivoted LAPACK gbtrf, ms);
(c) the formal solution(s). Measured for stage 1 in §10. **Design for the cost:** colour the Jacobian in two passes — the hydro/material
part with Duals over the 9 base unknowns (as now) and the group rows (which read the material only through χ, κ_E, κ_P, B and T) with
Duals over (ρ, T, x, E_g, F_g of the stencil) — or write the group rows' Jacobian analytically (they are linear in E_g, F_g); either keeps
the expensive material sweep at 54 partials. With that the per-step cost over grey is ≈ the group rows (cheap) + the wider LU (O(G³)) +
the G formal solutions of stage 2.

## 8. Boundary conditions

Outer edge (143 pc, the CMB at z = 19, T_CMB = 54.5 K): incoming isotropic intensity I_cmb b_g(T_cmb) per group (TITAN's
F = c g E_s − π(2g + 1)I_in with I_in → I_in,g and the VEF_SPH half-zone carry of E_g − E_b,g, `mg_esurf`). At 54.5 K the CMB is entirely in the
IR group (b_opt = 1e-64, the LW and ionising groups at the floor). Inner boundary: the regular centre (F_g = 0). Restart from a grey
checkpoint: E_g = E_cmb b_g(T_cmb) + (E_r − E_cmb)⁺ b_g(T_s), T_s = T_r inside the photosphere (τ ≥ 2/3) and the star's T_eff outside,
F_g = F_r b_g(T_s), renormalised to the exact sums.

## 9. Grey quantities the hydro needs as sums over groups

| quantity | grey run | multigroup |
|---|---|---|
| E_r, F_r (total-energy and gas+radiation rows, ∇·F, work, MLT, Δt control) | unknowns | unknowns, = Σ E_g, Σ F_g (algebraic rows) |
| radiation force on the gas | χ̄ F_r/c | Σ_g χ̄_g F_g/c |
| radiation pressure P_r | f E_r | Σ_g f_g E_g (= f E_r with the grey f, stage 1) |
| gas–radiation exchange | c κ_E E_r − 4π κ_P B in the E_r row | Σ_g in the group rows; the gas sees −Σ through the total row |
| chemistry energy moves (RAYQ, GASQ) | from E_r | from their group (stage 1: the optical group MGQG) |
| Eddington factors f, g, h | formal solution of the grey field | grey (stage 1); per group (stage 2), P_r = Σ f_g E_g |
| L_em, T_eff, photosphere | from E_r, F_r | the same sums; plus L_g per group (the emergent spectrum) |

## 10. Stage 1: the first coupled prototype (`MGROUPS=4`)

**What is built** (commits c2c41e8 … a0cf74b on `multigroup`; every piece default off):

* 4 groups (IR < 0.7551 eV | optical 0.7551–11.2 | LW 11.2–13.598 | ionising ≥ 13.598), E_g and F_g as Newton unknowns 10–17 (neqn 17,
  meqn 17 set by TitanFortran when MGROUPS is set), the grey E_r, F_r rows as sums, the group energy and momentum rows of §3 with the grey
  f, g, h for every group, SLABFLUX/SLABTIE per group, the outer boundary per group with the CMB at T_cmb = 54.5 K, the radiation force
  Σ_g χ̄_g F_g/c, and the group exchange both in the group rows and in the GASROW gas row of the dual-energy zones (the stack's
  internal-energy row has the exchange explicitly: it becomes Σ_g there).
* group opacities = grey means at the iterate × lagged G2 group ratios (§4), table zones 1; H(1s) absorption added to the ionising group
  of case-B network zones; in-group shape floor 3000 K.
* photo-rates from group dilutions W_g (§6): H⁻ detachment (piecewise J_ν), three-level β and P12 (optical group), LW (LW group),
  H(1s) photoionisation (new, ionising group); SLIMP's iterate factor from the optical group; RAYQ/GASQ from the optical group.
* E_g updated in the logarithm (clamp ±3, floor 1e-150 E_r), convergence weight E_g/(E_g + 1e-3 E_r), TR-BDF2 y*/save/restore/error norm
  for the groups; the pivoted banded LAPACK solver (JuliaSolver) for the 17-wide blocks; group fields in the checkpoint (.aux, MG only);
  restart from a grey checkpoint partitions the grey field (§8). Records `mg_rec.jls` every SNAPEVERY steps (MG only).
* Diagnostics: `EDIAG=1` (total-energy rows of every converged stage → ediag.csv), and `TIESMOOTH=ε` (§5 fix 1; test 9).

**Tests** (100 zones; restarts of copies of z100mm's checkpoint `z19z100mmS5_auto0`, step 14400, t = 237841.0 yr, M★ = 0.849 M☉,
photosphere at zone 26, r_ph = 116 R☉, T_eff ≈ 4390 K; z100mm's own phaseB.env + run.env (SLABFLUX=1 SLABTIE=1 SUBZONE=0); 8 threads,
cores 24–31 / 32–39):

1. **Unit test** (julia/mg_test.jl): all passed — Σ_g b_g = 1 (≤ 1.1e-16), b_g against quadrature 2.2e-10, d b_g/dT AD vs 4th-order
   difference 1.6e-10; grey identities of the group means 0.999–1.000 (κ_P, κ_E) and 1.000–1.007 (χ); grey totals of `group_fast` =
   `means_fast` exactly.
2. **Bit-identical off.** 30 steps, `t_mg10` (popiii-s6 43269f6) vs `t_mg11` (c2c41e8): 591/591 state arrays and the .aux identical
   (audit/ckcmp.jl). Repeated for the final tree a0cf74b (with the GASROW, TIESMOOTH, EDIAG and photo-rate hooks): `t_mg20` vs `t_mg10`,
   591/591 + .aux identical.
3. **Grey vs multigroup over 400 steps** (`t_mg13` grey, `t_mg14` MGROUPS=4; steady window 14500–14800, the first 100 steps are the restart
   transient of the group partition):

| | grey `t_mg13` | MGROUPS=4 `t_mg14` |
|---|---|---|
| s/step (steady, 100-step rows) | 1.65–1.71 | 2.45–2.55 (×1.48) |
| Newton failures (TR + BDF) /100 steps | 18–19 | 21–22 |
| model time per 100 steps [yr] | 0.024–0.027 | 0.020–0.022 |
| Δt median [s] | 1.15e4 | 9.5e3 |
| L_em at 1.5 r_ph, median (rms ln) [L☉] | 6507 (0.7 %) | 6323 (1.3 %; one −9 % dip at 14510, after a 1.7e4 s step) |
| L_ph, T_eff (median) | 4467 L☉, 4387 K | 4260 L☉, 4336 K |
| photosphere | zone 26, 115.5–116.3 R☉ | the same |
| max \|Σ_g E_g/E_r − 1\| | — | ≤ 2e-12 (5e-8 once) |
| L through the outer boundary | −1.0e5 L☉ (CMB boundary artefact of the grey run, ~3e-7 of the CMB flux) | −1.0e5 L☉, all in the IR group |

   Sum of the groups against the grey run: the same photosphere zone and radius, L_em 2.8 % and T_eff 1.2 % lower. The emergent spectrum
   at 1.5 r_ph is IR 16.7 % | optical 83.3 % (a 4390 K blackbody has 18.1 % below 0.7551 eV); at r_ph IR 21 %.
4. **Energy conservation** (`EDIAG=1`, 200 steps each, `t_mg15` grey, `t_mg16` MG; the trajectories are those of t_mg13/t_mg14 bit for bit:
   the diagnostic is passive). The total-energy rows evaluated at every converged stage leave an imbalance of **3741 L☉ (grey; p10–p90
   3737–3745) and 3754 L☉ (MG; 3739–3768)** as a luminosity. It is a property of the grey run (constant, ~3.7 % of the outer-boundary
   flux artefact; the dual-energy / flux-tie zones), not of the groups: multigroup adds 13 L☉ (0.35 %) to it, with the gas–radiation
   exchange carried entirely by the group rows.
5. **Photo-rates against STARLIGHT/LOCALJ** (t_mg16, group W_g over the grey W of the same zone, median of 40 records): H⁻ detachment and
   the three-level rates (optical group) **0.97–1.03 × grey** from the photosphere to 1e5 R☉, 1.05–1.40 at 1e5–4e5 R☉; the IR group 0.87
   (not used by any rate); **LW 1.2 × at 116 R☉ rising to 1e3 × beyond 1e4 R☉** (the LW band is only Rayleigh-scattered in the molecular
   envelope, κ_E,LW/κ_E ~ 1e-7, while the grey W falls as the optical light is absorbed by H⁻: the effect multigroup is for, but see 6);
   H(1s) photoionisation (new) W_ion/W ≤ 4e-12 outside the photosphere: negligible at T_eff 4400 K.
6. **Emergent spectrum against the IonFS formal solution** (branch ionfs-v2, julia/ionfs_post.jl, on the same snapshots 14600, 14700,
   14795 of both runs): IonFS gives Qem_LW = 1.1–1.35e41 s⁻¹ and Qem_H = 0.9–1.3e38 s⁻¹ leaving r_ph, i.e. L_LW/L ≈ 1.5e-7 and
   L_ion/L ≈ 1.5e-10 (×12.4 and ×14.6 eV); its T_eff 4332–4339 K (MG snapshots) and 4385–4395 K (grey) match the runs'. **MGROUPS=4 at
   r_ph: L_LW/L = 1.1–1.5e-10 and L_ion/L ≈ 1e-19** — 1e3 and 1e9 below the formal solution. The major groups are right (the IR/optical
   split and the luminosity), the minor groups are not: the LW and ionising photospheres lie elsewhere than the grey one (LW: Rayleigh-thick
   where the grey field is thin; ionising: H(1s)-thick within ~1e3 cm above the photosphere), and these groups are closed with the grey
   f and the grey flux-tie h, which fix their free-streaming geometry at the grey photosphere. Their luminosities, and with them the
   LW and H(1s) rates, are not usable before stage 2a (per-group Eddington factors). Also tried (t_mg17, t_mg18): Newton in E_g instead of
   ln E_g with every group converged above 1e-12 E_r — the ionising group then flip-flops between ~1e-22 and ~1e-49 of E_r at the
   photosphere from step to step and Δt fell to 446–2228 s; reverted.
7. **Cost** (CPLPROF, 50-step blocks after the restart): grey matgen 64.5 s per 50 steps (1514 Newton iterations, 42.6 ms each), matslv
   (block pentadiagonal, static 9×9) 0.6 s; MG matgen 84.7 s (1588 iterations, 53.3 ms each: ×1.25 per iteration from the 102- instead of
   54-partial Duals, ×1.05 more iterations) and ~16–18 s of banded LAPACK LU (n = 1768, bandwidth 50; not timed by CPLPROF since the
   solver is replaced after the timers are installed: from the difference of the totals). The ×1.48 per step splits into ×1.31 Jacobian
   assembly and ~0.17 for the wider linear solve; both have the remedies of §7/§11. The run's static block-pentadiagonal solver
   (BlockSolver.Penta, pivoting only inside a block) is not usable for neqn = 17: `t_mg23` (MGSOLVER=penta) diverged in its first step
   (corrections 1e10–1e13, all coupled zones decoupled, Δt → 1e-5 s); the pivoted banded LU is required as it stands.
8. **Final tree** a0cf74b (log update with the 1e-150 floor): `t_mg21`, 200 steps — 22 failures/100, 2.39 s/step, L_em(1.5 r_ph) median 6289
   L☉ (rms 0.8 %), T_eff 4337 K: the same as t_mg14 within its scatter (not bit-identical to it: the floor acts in the cold outer zones).
9. **TIESMOOTH=1e-3 on the grey stack** (`t_mg22`, 400 steps): failures 18, 19, 18 per 100 steps against 18, 19, 19 (t_mg13), s/step and
   Δt the same: SLABTIE's max(h, 0) does not bind at this checkpoint (h stays far from 0), so fix 1 is not what limits the Newton here.

## 11. Plan of the remaining stages

1. **Stage 2a — per-group Eddington factors (needed for the minor groups, test 6).** TitanCore.eddfac! on group arrays (χ_g, κ_P,g,
   source with E_g and EDDSCAT, boundary I_cmb b_g), f_g, g_g, h_g at every iterate (VEFIMP), radiation pressure Σ f_g E_g in the total
   rows and MLT, the tie with h_g. Test: L_g at r_ph against ionfs_post (LW 1.5e-7, H 1.5e-10 of L at this checkpoint); grey vs MG L_em.
2. **Stage 2b — exact group opacities at the iterate** (group_fast generic in the number type inside NLOIT's material sweep; the lagged
   ratio goes) and **lines per group** (the LTE line factor of NLOIT assigned to the groups that hold the lines).
3. **Stage 2c — photo-rates fully from the groups**: one iterate factor per process (q_g of its group) instead of SLIMP's one per zone;
   LOCALJ with the piecewise J_ν (direct integrals or per-group tables) so that 6–8 groups are exact; **photon-conserving LW** (§6:
   σ_eff = −d ln f_sh/dN in the LW group's κ_E, the dissociation rate from E_LW at the iterate, the LW heat from the LW group); He I/He II
   photoionisation from the He groups (6–8-group sets). This retires STARLIGHT's W, SLWFLUX, SLIMP and SLSHIELD for these processes.
4. **Stage 3 — cost and Newton:** (a) a block solver with pivoting across neighbouring blocks (e.g. BlockSolver's zone-pair tridiagonal form
   with partial pivoting inside the 34×34 pair blocks) instead of banded LAPACK (−0.17 of the ×1.48; the unpivoted Penta fails, test 7); (b) two-pass colouring or an analytic Jacobian of the group rows so that the material sweep stays
   at 54 partials (target ≤ ×1.2 over grey for 4 groups); (c) the two Newton fixes of §5: TIESMOOTH (built; no effect at this checkpoint, test 9 — to be
   repeated where the photosphere is in the dark/bright switching of POPIII_SLABFLUX.md) and JFNK with the banded Jacobian as preconditioner for exact f, g, h derivatives (grey first).
5. **Stage 4 — validation and production tests:** 6- and 8-group runs; L_em steadiness over ≥ 1e4 steps; a from-IC 100-zone start through
   protostar formation (IC=abn02red on the z100mm mesh) with MGROUPS from the first step; the IonFS comparison at the break-out phase.

## 12. The grey stack's total-energy imbalance (~3.7e3 L☉ at z100mm step 14400)

Question (PI): the conservative total-energy rows, evaluated at every converged stage (`EDIAG`), leave 3741 L☉ in the grey run — 60 % of
the emergent L. What is it? Diagnostic `EDIAG=2` (TitanResidFast `zone_diag`: per zone the total-energy row residual, which rows the solve
used, the FLUXTIE weights, the radiation momentum row in its moment-equation form, the advection-limiter mismatch and ΔK). Runs `t_mg24`
(40 steps), `t_mg26` (30 steps) from the same checkpoint, grey stack, medians over the BDF stages (scripts in the scratchpad mg/ezone*.jl).

| where | imbalance [L☉] | of which explained by |
|---|---|---|
| zones 1–26 (the star inside the photosphere, total-energy rows) | −0.4 (Σ\|zone\| 11) | — (solved rows: 0) |
| zones 27–50 (r_ph = 116 R☉ … 3.6e4 R☉, the 10–49 km/s infall; internal-energy rows) | **+442** (Σ\|zone\| 1704, alternating ±150…580 zone to zone around the infall maximum) | advection-limiter mismatch −0.2; u·R_mom 0.1; the rest is the kinetic-energy/work discretisation of the dual-energy rows (ΔK/dt of these zones 298) |
| zones 51–87 (3.6e4 R☉ … 1.1 pc) | +19 | u·R_mom 23 |
| zones 88–100 (1.1 … 143 pc, CMB-dominated cloud; internal-energy rows, tie weight 1) | **+3280** | **u·R_mom = 3391** (zone by zone, e.g. 394 vs 375, 705 vs 555, 682 vs 875 L☉) |
| total | 3740 | — |

* It is **entirely the non-conservation of the dual-energy zones** (74 of 100 zones, every zone outside the photosphere, use the
  internal-energy/GASROW row: ETASW 0.6, ETASWTH, ETASWTIE); the zones on the total-energy row balance to −0.4 L☉. It is not accretion
  luminosity at the inner boundary or the moving mesh (zones 1–26: −0.4 L☉), not the chemistry or H₂ line sources (they are in both rows),
  not the table/network blend (interior zones balanced), not the separate van Leer limiters of e_g and E/ρ (−0.2 L☉).
* **88 % (3280 L☉) is in the outer cloud at 1–143 pc** and is, to 3 %, u × (residual of the radiation momentum equation) at the FLUXTIE
  interfaces: there the radiation row is the tie F = h c E, the gas feels χ̄F/c, but the energy rows do the compression work f E ∇·u of a
  field that is the CMB (E ≈ a T_CMB⁴), so total − kinetic − radiation rows leave −u·(∇·P + χρF/c) (the effect ETASW_TIE's docstring
  describes). It is a bookkeeping inconsistency of the CMB field at the 1e-2 level of its compression work, not an energy flow from or to
  the star or the gas (the gas row is solved; the radiation force of the tie flux there is ~1e-7 of gravity).
* **12 % (442 L☉ net, 7 % of L_em) is near the star**, in the supersonic infall just outside the photosphere, alternating in sign zone to
  zone: the internal-energy row plus the momentum row do not conserve e + K discretely where K/m ≫ e (kinetic-energy changes of the
  momentum discretisation are not returned as heat, or vice versa). This one can matter for the emergent luminosity.
* **Is it a bug?** No coding error found: total-energy rows everywhere (ETASW = ETASWTH = ETASWTIE = 0, `t_mg25`) conserve to −1.1 L☉ but
  the run fails after 23 steps (the photosphere jumps from zone 26 to 31; 66 Δt rejections against 8), as the dual-energy switches were
  introduced to prevent. The imbalance is the price of the dual-energy formulation and of the tie closure. Remedies (not built): (a) for the
  ledger, book u·R_mom of the tie zones explicitly (it accounts for 3391 of the 3740 L☉); (b) for the near-star 442 L☉, a dual-energy
  synchronisation that puts the kinetic-energy discretisation error into the gas row (e.g. the total-energy row's ΔE − ΔK − ΔE_r as a source
  of the internal-energy row where η is near the switch), to be tested for stability against t_mg25's failure.

## 13. Stage 2a: Eddington factors per group (then `MGVEF=1`; the only behaviour since §19)

**Built** (4cec045 … 691cbfe): after the grey formal solution, the same formal solution (TitanCore.eddfac!) once per group on the group's
arrays swapped into the state it reads (χ_g ≥ κ_E,g; absorption κ_E,g; emission κ_P,g B_g; the rest of χ_g scattering; E_g, F_g; the
background I_cmb b_g(T_cmb)) at every Newton update (VEFIMP): f_g, h_g, the tie weights of the group's own depth, g_g; the grey `fedd` then
holds Σ f_g E_g/Σ E_g (radiation pressure of the total rows). Diagnostic H⁺ per interface (TitanCore.HPON/HPLUS) for the IonFS comparison.

**Bugs found and fixed on the way** (each was in the stage-1 numbers of §10 as well, mostly invisible with the grey closure):
* in-group shape floor 3000 K broke Σ b_g κ_P,g = κ_P below 3000 K (§4; cold cloud over-emitted into the optical group);
* a group whose weight underflows (cold gas) fell back to the grey κ — the LW band then had the cold gas's H₂ CIA absorption and died within
  a few zones; now the in-group shape at max(T, 3000 K) for that group only (550e139, 7dcc6ae);
* restart partition: the grey excess over the CMB was given T_eff's shape out to 143 pc; now only in one star-lit region from the photosphere
  (2498992, de0b1ae). A residual: the outer cloud's own excess at 450–1100 K puts ~1e-3 of E into the optical group there, which streams out
  with f ≈ 1 (up to ~3e7 L☉ through the outer boundary; emission and absorption there are ~1e-5 L☉: a restart transient of the CMB-dominated
  cloud, decoupled from the gas);
* ionising group: H(1s) Kirchhoff–Milne recombination emission (K1 × n_1s*/n_1s, above 2500 K only — below, the floor of b_g broke the
  e^{χ/kT} e^{−hν/kT} cancellation, t_mg32) and the matching ground-state recombination a1 x_e x_H⁺ in the network where the group
  photoionisation is on (b1e0c5b, de0b1ae; `MGMILNE`).

**Runs** (z100mm checkpoint, 4 groups): `t_mg36` (300 steps, EDIAG), `t_mg38` (120 steps, H⁺ diagnostic), against grey t_mg13/t_mg15.

| | grey | stage 2a (t_mg36), steps 14500–14700 |
|---|---|---|
| s/step | 1.65–1.71 | 2.7–2.8 (×1.65: 5 formal solutions per update) |
| Newton failures / 100 steps | 18–19 | 10 |
| model time / 100 steps [yr] | 0.024–0.027 | 0.019–0.021 |
| L_em at 1.5 r_ph, median (rms) | 6507 L☉ (0.7 %) | 6493 L☉ (7.5 %; 6221–7361) |
| T_eff | 4387 K | 4498 K |
| total-energy imbalance (EDIAG) | 3741 L☉ | 3801 L☉ |

**Gate** (L_LW/L, L_ion/L at r_ph against ionfs_post.jl on the same snapshots 14450–14515 of t_mg38; IonFS's Qem × the band's mean photon
energy in B_ν(T_eff), over its L_run; MG: the outgoing L⁺_g = 4π r² 4π H⁺_g of the group's formal solution at the same interface — the light
leaving the layers inside, as IonFS's vacuum-above formal solution — and the net L_g):

| step | IonFS L_LW/L | MG L⁺_LW/L (net) | IonFS L_ion/L | MG L⁺_ion/L (net) |
|---|---|---|---|---|
| 14450 | 9.7e-9 | 2.3e-5 (3.8e-8) | 2.1e-11 | 3.3e-20 (3.5e-20) |
| 14475 | 1.5e-8 | 1.9e-5 (4.3e-8) | 8.2e-12 | 2.4e-12 (1.5e-20) |
| 14500 | 3.0e-9 | 1.9e-5 (3.0e-8) | 2.5e-11 | 5.5e-12 (2.5e-20) |
| 14515 | 3.6e-9 | 1.8e-5 (3.8e-8) | 2.1e-11 | 3.7e-12 (2.1e-20) |

* **Ionising group: outgoing flux 0.18–0.29 × IonFS in 3 of 4 snapshots** (×3.5–5.5 low; 1.6e-9 × in the fourth): from 1e-9 × before the
  Milne emission. The net flux at r_ph is ~1e-20 of L because the first zone above (neutral H, τ_1s ~ 1e9) absorbs and re-emits at nearly the
  same T — IonFS's own ray finds Qesc_H = 0 as well. Gate (factor 2): not met, close.
* **LW group: not met.** The outgoing LW at r_ph is 1e3–6e3 × IonFS's, the net 3–10 ×. The LW band above the photosphere is
  Rayleigh-thick (χ_LW ≈ 0.36 cm² g⁻¹, f_LW = 1/3 out to ~1e3 R☉), so outgoing ≈ inward and the net is small; the outgoing excess means the
  LW source function inside r_ph is far above IonFS's. Suspect: the H(n ≥ 2) bound–free absorption at 11–13.6 eV, which the G2 continuum
  takes from the three-level atom's n = 2 while IonFS puts n ≥ 2 in LTE relative to the continuum (n_e n_p) — a lower n = 2 makes the
  LW band thermalise deeper and hotter. To check next: the group's κ_E,LW/κ_P,LW profile against IonFS's coeffs3 on the same snapshot.
  Also note IonFS's LW itself varies ×5 between snapshots 25 steps apart (9.7e-9 → 3.0e-9), and was 1.5e-7 on the stage-1 snapshots
  (different photosphere structure).
* Bit-identity off for the final tree 691cbfe (EDIAG=2, zone_diag, HPON, starlight_terms' a1, all stage-2a code): `t_mg39` vs `t_mg10`,
  30 steps, 591/591 state arrays + .aux identical.

## 14. Stage 2a continued: the LW and ionising groups, the outer-cloud optical reservoir

**H n = 2 populations by regime** (snapshot t_mg44 step 14500; three-level n₂ = the network's own atom, PopIIIMaterial.n2_tl3, recorded per zone;
scratchpad mg/lwpop.jl):

| zones | T [K] | n₂ three-level | n₂ Boltzmann (LTE to 1s) | n₂ Saha (LTE to the continuum, IonFS) |
|---|---|---|---|---|
| 18–25 (τ ≫ 1, below the photosphere) | 37 400–7 400 | 1.7e14 … 1.6e9 | 1.6e14 … 1.4e9 | 1.1e14 … 1.6e9 (all three within 1–30 %) |
| 26–27 (photosphere) | 4 830–4 800 | 8.4e4, 3.0e4 | 9.2e4, 4.1e4 | 5.8e4, 1.1e4 |
| 28–34 (envelope 120–260 R☉) | 3 320–1 825 | 6.1e2 … 7.4e-3 | 0.43 … 1.2e-15 | 1.1e4 … 52 |

The three-level atom is LTE where it should be (the thick layers), between the two LTE limits in the photosphere, and in the irradiated,
over-ionised envelope 10–1e4 × below IonFS's LTE-to-continuum value (the star's Balmer-continuum photoionisation β ≫ collisional and
recombination rates empties n = 2; b₂ = 1 relative to the continuum ignores that) and 1e3–1e13 × above Boltzmann (recombination and Lyα
pumping fill it). The three-level value is the physically right one in every regime; IonFS's assumption is not, above the photosphere.

**But n₂ does not set the LW band.** The H n ≥ 2 bound–free at 11.2–13.6 eV is ≤ 1e-5 cm² g⁻¹ above the photosphere with *any* of the three
n₂ (G2 group means, the same snapshot), against the band's Rayleigh extinction 0.36 cm² g⁻¹ — so the n ≥ 2 absorption, now added to the LW and
ionising groups of case-B zones with the three-level n₂ (0998ca3, `MGN2BF`), changes nothing measurable (t_mg45 with it off has the same perf record as
t_mg36 to the printed digits). What did set the LW band was a **numerical** absorber: the ground state's dissolved Lyman pseudo-continuum (G2Opacity's DIS window,
q ≤ 1/1600, 13.590–13.598 eV) fell into the LW group, and in a Planck (arithmetic) mean that 6e-4-wide sliver of ground-state absorption raised
κ_E,LW ×1e5 in the LTE zones below the photosphere (zone 25: 9.5e3 against 0.07 cm² g⁻¹), thermalising the whole band at 7400 K one zone
deeper and 2500 K hotter than the front. The RADGROUPS trial met the same effect with the H(1s) continuum. Fix: the LW/ionising edge at the
onset of the dissolved window, χ_H(1 − 1/1600) (34318f8); the sliver is ground-state absorption and belongs with the ionising group.

**Gate after the fix** (t_mg47, IonFS on the same snapshots 14420–14450; MG outgoing L⁺ of the group formal solution at r_ph):

| step | IonFS L_LW/L | MG L⁺_LW/L | MG net L_LW/L | IonFS L_ion/L | MG L⁺_ion/L |
|---|---|---|---|---|---|
| 14420 | 1.9e-8 | 1.6e-6 (×82) | 6.2e-8 | 6.2e-12 | 2.3e-11 (×3.7) |
| 14430 | 2.8e-8 | 5.7e-7 (×20) | 1.2e-8 | 4.6e-11 | 2.5e-11 (×0.54) |
| 14440 | 2.0e-8 | 2.1e-6 (×104) | 5.5e-8 | 6.4e-12 | 3.9e-12 (×0.61) |
| 14450 | 2.0e-8 | 1.8e-6 (×91) | 5.6e-8 | 7.9e-12 | 6.6e-12 (×0.83) |

* **Ionising group: within a factor 2 of IonFS in 3 of 4 snapshots** (0.54–0.83; ×3.7 in the fourth), from 1e-9 × before the Milne emission and
  0.2–0.3 × before the edge fix. The quantity is exponentially sensitive (hν/kT ≈ 30 at the photosphere: a factor 2 is 2–3 % in the
  temperature where τ_1s = 2/3), so this is as close as one zone across the photosphere allows. The net ionising flux at r_ph stays ~1e-20 L:
  the first zone above absorbs it (IonFS's ray: Qesc_H = 0 as well).
* **LW group: outgoing 20–100 × IonFS** (from 1e3–6e3 ×), net 0.4–3 × IonFS. Remaining difference identified, not settled: the band is
  Rayleigh-scattering-dominated above the photosphere, and the two codes' Rayleigh cross sections differ there — G2 holds σ_Ray at its
  1300 Å value at shorter wavelengths, IonFS (ContinuumOpacity.alpha) uses the λ⁻⁴…λ⁻⁸ fit, 4× larger at 1050 Å and diverging toward Lyα;
  neither is valid between the Lyman lines (resonant scattering). More scattering above the front lowers the outgoing flux. IonFS used no
  sub-zone points on these snapshots (its front-zone opacity scaling inactive, checked), and its own L_LW varies ×1.5–5 between snapshots.
  The LW group is therefore fixed to within its scattering opacity; the dissociation rates need 2c's photon-conserving LW absorption anyway.

**Outer-cloud optical reservoir: a restart transient, not a decoupling.** In t_mg36 the optical group's energy in zones 94–100 (1.1–143 pc),
U = 7.5e49 erg, falls at dU/dt = −0.97 × its outflow through the outer boundary (4.0–4.8e5 L☉), while its emission − absorption there is
−1.4e-4 L☉ (scratchpad mg/optout.jl): it is the initial partition draining at c over r/c ≈ 1e3 yr, decoupled from the gas. The grey field's
excess over the CMB out there cannot be the cloud's own emission (1e-4 L☉): it is the grey CMB solution's residual. Re-partitioning it at
T_CMB, or as starlight capped at L/(4πr²c) plus CMB, removes the reservoir but fails the first step (t_mg40–t_mg43: the logarithmic update
cannot move a group by 200 decades in one step); kept the working partition (14a45a9). From the IC the reservoir does not arise.

**Stage-2a state** (t_mg47, 34318f8, steps 14420–14480): L_em(1.5 r_ph) median 6987 L☉ (rms 4.4 %), T_eff 4502 K, Δt median 9.8e3 s.

## 15. Round 3 (branch `mg2b`, from 4f1fe93): grey bit-identity re-verified

`t_mb01` (tree 4f1fe93, MGROUPS unset, 30 steps from the step-14400 checkpoint, cores 32–39) against `t_mg10` (popiii-s6 43269f6, the same
30 steps): the final checkpoint's `.aux` is byte-identical (md5 d540837f…), the decompressed `.tstate` is byte-identical (md5 246c3b43…; the
`.gz` files differ only in the gzip header time), and the run logs (121 lines, every step record) and segment outputs (161 lines) differ in
two wall-time lines only (`EP call 0.1 s`, the NLOIT timing summary); the NLOIT counters are equal (1 014 006 ratio evaluations, 88 779 slope
refreshes). The step-14400 checkpoint used here and below is the copy kept in `runs/t_mg10/ck` (md5 aux 705f40fe…, tstate.gz f9ff2599…):
z100mm's own `z19z100mmS5_auto0` rotates and was overwritten by the production run on 16 Nov 21:08.

## 16. H(1s) Rayleigh and Raman scattering between Lyα and the Lyman limit (46fe7b4)

**Source.** Kokubo 2024, MNRAS 529, 2131 (bibcode 2024MNRAS.529.2131K, refereed; found with `scix`, read in full): the Kramers–Heisenberg
cross sections of H(1s) with analytic radial integrals over the bound and continuum intermediate p states — Rayleigh σ_1s(ν) and the Raman
branches 1s → 2s, 3s, 3d, 4s, 4d. `julia/HScatter.jl` evaluates his sums (1000 bound states + the continuum integral, the tail of the bound
series analytic), every resonance regularised with the radiative width of np → 1s (his footnote). Branches to n_B ≥ 5 (open above 13.05 eV)
are not in the source and are left out. Checks in a limit (`hscatter_check`, scratchpad `mb/t1/hs1.jl`): the Thomas–Reiche–Kuhn sum of the
oscillator strengths used is 1.0000000018; σ_1s/(σ_T ε⁴) → 1.26563 = (9/8)² for ε = hν/χ_H → 0 (static polarisability 9/2 a₀³).

**What it shows for the LW band (11.2 eV … χ_H(1 − 1/1600)).**

* The low-energy expansion in the code (ContinuumOpacity `σ_ray_H`, Z0Physics `σRay`; G2 holds it at its 1300 Å value below 1300 Å) is not
  valid there: ratio to the exact σ_1s 0.855 at 1900 Å, 0.538 at 1520 Å, 0.124 at 1302 Å; between the Lyman lines σ_1s swings between
  resonances and zeros (zeros at 11.682, 12.604, 12.986, 13.182, 13.297, 13.370 eV).
* **There are no escape windows.** At the zeros of σ_1s the Raman cross section is 3–3.9e-25 cm²: where the atom does not scatter the photon
  it destroys it (1s → 2s + an optical photon at ν − ν_Lyα; the atom returns by two-photon decay). Band minima: σ_1s + σ_Ram ≥ 2.4e-25 cm²,
  effective (thermalisation) cross section k_eff = √(3σ_Ram(σ_Ram + σ_1s)) ≥ 2.3e-25 cm²; medians σ_Ram 2.8e-25, σ_1s 1.2e-24, k_eff 7.6e-25 cm².
  Band-averaged transmission ⟨e^{−k_eff N}⟩: 0.36 at N_HI = 1e24, 6.0e-3 at 1e25, 3e-13 at 1e26 cm⁻².
* On the checkpoint the H I column above the photosphere is 7e26–1e27 cm⁻², and every zone out to 3e4 R☉ has N_HI ≥ 1e25 cm⁻² on its own:
  **no LW photon of the photosphere reaches the envelope**; each zone is LW-thick in the best window.

**In G2 and the group rows** (the LW group only; the grey means are untouched — `group_fast` takes the sub-grid only when called with group
edges):

* flux mean χ_LW: harmonic mean of (smooth extinction of the G2 nodes, interpolated) + n_1s(σ_1s + σ_Ram) over a sub-grid of the band, weight
  ∂B_ν/∂T at the colour temperature of the light. The sub-grid is 221 cells of 32 table cells each with the cell's harmonic H(1s) cross
  section (its transmission) and Raman share; against the full 7044 cells the group means agree to 0.7 % where H(1s) dominates the extinction
  (smooth part ≤ 1e-25 cm² per atom) and χ_LW to 2 % everywhere (`mb/t1/compress.jl`; per atom χ ≈ 7.0–9.3e-25 cm², κ_Ram ≈ 2.1–2.9e-25 cm²
  for 3000–30 000 K);
* energy mean: Raman is absorption in the LW group's energy row, κ_Ram = χ_LW ⟨σ_Ram n_1s/χ_ν⟩ (in-group spectrum ∝ B_ν/χ_ν of the harmonic
  mean: photons sit where the gas is transparent, and the unresolved line cores, where they are trapped, do not count);
* the destroyed LW photon's energy goes to the group of its Stokes partner (optical), and the inverse process (H(2s) + optical photon → LW
  photon, anti-Stokes) is the LW group's source: per mass c κ_Ram (C E_opt − ω E_LW) into the LW group and the same out of the optical one
  (`M.xfer`; energy moves between two groups, the gas row sees nothing). By detailed balance of the Kramers–Heisenberg rate (g_1s = g_2s)
  the inverse-Raman source function is S_ν = (2hν³/c²)(n_2s/n_1s) n̄(ν − ν_Lyα), so C = (n_2s/n_1s) e^{E21/kT_w} b(pair)/b_opt(T_w) with the
  three-level atom's n_2s = n_2/4. LTE check on the run: zones 18–25 (T 7500–37 000 K) have C E_opt/(ω E_LW) = 0.99–1.05 with
  E_LW = (1.000 … 1.02) aT⁴ b_LW(T), and Σ_g of the transfer is zero by construction.

**What LW field the photosphere really emits** (t_mb02, 60 steps from the checkpoint; scratchpad `mb/t1/ram.jl`, `n2var.jl`):

* Out of r_ph: L⁺_LW/L = 1.7–2.4e-9, i.e. 0.86 × the Planck share b_LW(T_eff) = 9.8e-10 of the outgoing half flux (Q ≈ 2.0–2.6e39 s⁻¹). The
  net LW flux through r_ph is 3e-11 L: the zone above takes it (Raman conversion time 1/(c κ_Ram ρ) = 0.1–0.4 s in zones 26–28).
* Above that the LW field is not photospheric light at all: it is the local inverse-Raman source of the optical field on excited hydrogen,
  E_LW/E_r ≈ 1e-13 in zones 29–37 (126–740 R☉), with the transfer in balance to 1e-3 (C E_opt/ω E_LW = 1.000). In units of the
  undiluted photospheric Planck function, S_LW/B_LW(T_c) = 1.3e-4 (zone 29), 5.7e-6 (zone 36), 1e-5 (zones 40–41, 2000–3000 R☉),
  1e-6 (zone 44), 3.6e-11 (zone 49, 2.8e4 R☉) — against the geometric dilution W = 0.47, 1.7e-2, 1e-3–5e-4, 9e-5, 6e-6 that STARLIGHT's
  W B_LW(T_c) assumes: **lower by 3.6e3, 3e3, 50–100, 90 and 1.7e5.**
* **Uncertainty.** The field is proportional to n_2s. (i) The three-level atom pumps 1s → 2s with Λ_2s n̄(Lyα), one power of the dilution;
  two-photon absorption is quadratic in the occupation numbers (W² in the Wien limit). With W² the source drops by 1.7–3× in zones 29–36,
  not at all in zones 38–45 (there recombination, α_B n_e n_p, feeds n = 2: 77–100 % of the rate) and by 50–160× in zones 46–49. With no
  radiative pumping at all (collisions + recombination) the numbers are the same as with W² to 10 % outside zone 33 and 1.4–5× below the
  code's inside. (ii) Where recombination feeds it, n_2s is linear in n_e n_p, so it carries the envelope's ionisation fraction (4e-5) with
  it. (iii) The Sobolev escape factor of Lyα in the atom has no meaning at N_HI ≥ 1e25 (damping wings thick); the Lyα term is 1e-5 of the
  pumping, so this does not matter for n_2 here. (iv) 2s : 2p is taken statistical. **So: photospheric LW is known to ~20 % (two codes) and
  irrelevant beyond one zone; the envelope's LW field is 2–5 decades below the diluted Planck field, and uncertain by a factor ≤ 5 inside
  1e4 R☉ and by two orders of magnitude beyond**, where it is too small to matter either way (S/B ≤ 1e-9). The grey stack's `n2_tl3` is not
  changed in this round (it belongs to the chemistry); its one-power pumping term should become W n̄ when the three-level atom reads the
  group fields.

**IonFS with the same physics, and the gate redone.** `mb/ifs/ionfs_post_ram.jl` (a copy of tree 3499e3a's `ionfs_post.jl`): 440 extra
frequencies on the HScatter cells in the LW group, exact σ_1s in place of the expansion, Raman as absorption with the LTE source (the layers
inside r_ph, where the run's n_2 is within a factor 2–4 of LTE). Its LW photon rate out of r_ph falls from 1.1–1.7e40 s⁻¹ (control with
the old opacity on the same frequencies, `IFSRAM=0`) to 2.0–2.6e39 s⁻¹. Gate on t_mb02's snapshots (MG outgoing L⁺_g of the group formal
solution at r_ph over the net L):

| step | IonFS L_LW/L | MG L⁺_LW/L | ratio | IonFS L_ion/L | MG L⁺_ion/L | ratio |
|---|---|---|---|---|---|---|
| 14430 | 1.99e-9 | 1.73e-9 | 0.87 | 7.5e-12 | 3.4e-12 | 0.45 |
| 14440 | 2.25e-9 | 1.85e-9 | 0.82 | 8.9e-12 | 6.0e-12 | 0.67 |
| 14450 | 2.94e-9 | 2.36e-9 | 0.80 | 1.34e-11 | 8.0e-12 | 0.59 |
| 14460 | 2.15e-9 | 1.96e-9 | 0.91 | 8.3e-12 | 7.2e-12 | 0.87 |

**LW: 0.80–0.91 of IonFS on all four snapshots (was ×20–104).** The whole previous discrepancy was the scattering opacity: with the exact
cross sections and the Raman sink in both codes they agree to 20 %. Ionising: 0.45–0.87 (one snapshot 10 % outside a factor 2; §14's
sensitivity argument applies). IonFS's carrier beyond r_ph has no H I scattering or Raman (its `Qesc_LW` ≈ 0.94 Q_em is therefore not an
escape rate; with the band transmission above nothing escapes).

Newton failures and Δt of t_mb02 are those of t_mg47 over the same 60 steps (37 against 38 rejected attempts in the restart transient).

## 17. Stage 2b: group opacities, emissivities and lines at the Newton iterate (e88345e)

**What changed.** The lagged group ratios of stages 1/2a (`mg_ratios!`, `MGMILNET`; §4, §6 describe them and are superseded by this
section) are deleted, not switched off. Each zone carries a record of 7 numbers per group — the ratios r_E, r_P, r_R of the group's
κ_E, κ_P, χ_R to the grey means, the group's continuum κ_E, the ground-state photoionisation opacity K_1, its Milne emission A_1, the
Raman opacity — plus two per Raman pair and (n_2, T_w): `mg_nv() = 7G + 2·pairs + 2` (`MGRad.jl`). The record is evaluated from the
iterate's own composition in the same NLOIT call that gives the grey ratios (`material_opacg!`), and `mg_level` turns it and the grey
(χ, κ_E, κ_P) of the same level into (κ_E,g, χ_g, κ_P,g, A_1). The old time level's record is the converged record of the previous
step (`mg_fill!` → `MGVN` → `MGVO`).

* **Deviation from the plan ("group_fast generic in the Dual type").** The record's Jacobian is the same finite-difference log-slope set
  as the grey ratios' (`mg_slope`, from the same `nlo_ratio` calls), not an AD pass through `group_fast`: the grey NLOIT ratios are
  linearised that way, and one linearisation for both keeps Σ_g rows = grey row exact in the Jacobian as well as in the residual.
* **Lines per group.** The table opacity's line part is distributed with the Z0 line list's Planck-weighted shares per group
  (`mg_linetab!`, `mg_lines`) instead of the continuum ratio. The Lyman lines inside the LW band are left out of the shares (they are
  the Lorentz wings of §16, already in the continuum on the fast grid).
* **Defect of stage 2a found on the way.** 2a formed κ_E,g = (lagged continuum ratio) × (line-including grey κ_E) and floored
  χ_g ≥ κ_E,g. At step 14450: zone 23 κ_E,LW 2.27e3 cm² g⁻¹ (2a) against 49.5 (2b) with χ_LW ≈ 90; zone 26 0.381 against 0.119;
  ionising group zone 26 8.0e6 against 2.7e6, zones 22–25 30–60× lower in 2b. In the interior the floor was 3–400× the Rosseland
  mean, so the groups did not sum to the grey diffusion flux. Replaced by `mg_chif` (Rosseland mean where the zone is thick,
  absorption mean with weight e^{−χ_R m} where it is thin; docstring in `MGRad.jl`).
* **Milne emission** A_1 from the same K_1 at the iterate. Unit check of the implied α_1 against α_A − α_B: 1.065 (5000 K),
  1.018 (1e4 K), 1.006 (2e4 K), 1.011 (4e4 K).
* **Line cooling** of the coupled zones (H₂ rovibrational, HD, atomic; LINEIMP at the iterate) is emitted into the IR group (`Mg.lcl`,
  group `MGLG`) with the gas row's time weights, so Σ_g rows = grey row holds to round-off (as committed in 2b only where the gas row
  is the internal-energy row; made consistent for every row type in §20.4). *Merge note for energy-compat:* this is one
  added source term in the group energy row; the tie and boundary rows are untouched.
* **`G2Opacity.group_fast`**: function barrier and task-local scratch (3.5 ms and 1.8 MB per call → 0.1 ms and 5 kB); the LW band is
  carried on a compressed sub-grid (`LWSTRIDE = 32`, §16).

**Sum identities.** By construction E_r = Σ E_g (max |ΣE_g/E − 1| ~ 1e-12 in t_mb06) and the gas row's exchange is Σ_g. The record's
own Σ_g r_E b_g − 1 ≈ 0.9–1.1e-2 and Σ_g r_P b_g − 1 = 3.6e-2 are *not* a multigroup error: they are the Planck-quadrature error of the
484-node fast grid against the analytic band fractions b_g (bquad.jl: optical +6.4e-2 at 186.5 K; LW −1.0…−6.6e-2; ionising +0.71 at
1000 K falling to +5e-4 at 7.5e4 K). With the grid's own weights the identity holds to ≤ 1e-15 (unit test). The group means are
normalised to the grey mean of the same grid, so the error does not enter the rows.

**Grey path** (MGROUPS unset) bit-identical to 4f1fe93: t_mb05 against t_mb01, logs and final state md5
246c3b436a9e423b0c6fafc6710cfec4.

**Gate: 200 steps from the step-14400 checkpoint, 100 zones, MGROUPS=4 (t_mb06) against stage 2a (t_mg47).**

| | 2b (t_mb06) | 2a (t_mg47) |
|---|---|---|
| Newton failures / 200 steps (per 50: ) | 59 (31, 9, 10, 9) | 44 (31, 11, 5, 5) |
| error rejects | 0 | 8 |
| Newton failures after step 14450 | 28 | 13 (+8 error rejects) |
| median Δt of the failing attempts | 1.95e4 s | 1.33e4 s |
| simulated time per step, steps 14460–14600 | 8.7e3 s | 7.9e3 s |
| L(1.5 r_ph) median, rms | 6993 L☉, 0.47 % | 6955 L☉, 5.45 % |
| r_ph median | 115.64 R☉ | 116.34 R☉ |
| T_eff from (L, r_ph) | 4908 K | 4887 K |
| wall time per step, steps 14500–14600 | 2.96 s | 2.99 s |

*Verdict, not weakened:* the Δt gate is met in steady state (+11 % simulated time per step, +17 % per wall second); the luminosity noise
is 10× smaller; cost equals 2a (grey: 1.65–1.71 s/step). **The Newton-failure count is higher (59 against 44; all rejects 59 against
52).** The pattern is the step controller (limited by x_H2 in 171 of 200 accepted steps) growing Δt until Newton fails and cutting by
4; 2b's failure threshold lies 1.5× higher, and the controller probes it more often. Counting all rejected attempts per simulated time after step 14450: 2b 28 per
1.22e6 s, 2a 21 per 1.10e6 s — still 20 % more. Suspected obstruction: the controller has no memory of the last
failing Δt; this is the grey stack's controller and was not changed.

**IonFS gate on stage 2b (t_mb06, snapshots 14450/14500/14550/14600, `mb/ifs06`): NOT met.**

| step | IonFS L_LW/L | MG L⁺_LW/L | ratio | IonFS L_ion/L | MG L⁺_ion/L | ratio |
|---|---|---|---|---|---|---|
| 14450 | 3.68e-9 | 1.32e-9 | 0.36 | 1.74e-11 | 2.76e-12 | 0.16 |
| 14500 | 3.64e-9 | 1.33e-9 | 0.36 | 1.72e-11 | 3.01e-12 | 0.17 |
| 14550 | 3.70e-9 | 1.35e-9 | 0.36 | 1.77e-11 | 3.02e-12 | 0.17 |
| 14600 | 3.47e-9 | 1.45e-9 | 0.42 | 1.63e-11 | 3.47e-12 | 0.21 |

Suspected reasons, partly quantified, none proven:
1. *2a's agreement (0.80–0.91; §16) was partly fortuitous.* It rested on the κ_E,g defect above: an absorption opacity 3–50× too high
   in the LW and ionising groups raises the thermal source at the group photosphere.
2. *One albedo per group.* ε = κ_E/χ in the photospheric zone is 0.22 in 2b (0.67 in 2a): surface source factor √ε/(1 + √ε) ≈ 0.32
   against 0.45. Frequency-resolved transfer lets LW photons out through the windows between the Lyman wings where a single group mean
   cannot. The sensitivity to scattering is large in IonFS itself: without Rayleigh/Raman (`IFSRAM=0`, `mb/ifs06n`) its L_LW/L is
   1.4–1.6e-8, ×3.9–4.5 above the result with scattering (L_ion unchanged).
3. *The group photospheres lie in the unresolved temperature jump* between zone 26 (7525 K) and zone 27 (4861 K): B_LW changes by
   e^{−10.5} across one interface; d ln B/d ln T = 19 (LW), 23.6 (ionising). A factor 2.7 is 5.2 % in T (390 K of the 2660 K jump), a
   factor 5–6 is 7.6 %.

General remedy (not built): opacity-binned sub-groups (window/wing) in the LW band, which give the band two albedos; not a tuned
floor. What the shortfall means for the science at this epoch: nothing (T_eff ≈ 4500–4900 K; L_LW/L ~ 1e-9, and §16 shows the envelope
absorbs it within one zone). It matters when T_eff rises; the gate is repeated with the final configuration in §20.

## 18. Stage 2c: photo-rates and photo-heating from the group fields inside the solve (672c2fd)

Branch `mg2b`. With `MGROUPS` the chemistry's radiation field **is** the group fields at the Newton iterate. The grey star-light paths
(STARLIGHT's dilution W, SLWFLUX, the SLIMP variants, SLSHIELD, LOCALJ) no longer act in an MGROUPS run; they are still in the code for the
grey stack and are listed as removable in §18.8. Grey (MGROUPS unset) stays bit-identical to 4f1fe93 (§18.6).

### 18.1 What the solve sees

* **Star light of a zone** = c u_g = c(E_g − E_cmb b_g(T_cmb)) of every group (`mg_cu`; floor MGCUFL = 1e-60 erg cm⁻² s⁻¹ so that ratios
  exist where a group has underflowed; 1e-240 gave 0·∞ in the rate partials). No free-streaming floor, no cap at W = 1, no W = 1 rule for
  thermalised zones: the group energies carry all of that. The in-group spectral shape is B_ν(T_c) with the colour temperature of the
  SLBLEND/SLEB rule at the iterate (`mg_tc`).
* **Local variables of a coupled zone** (`cpl_zone_qg`, `cpl_g`, `cpl_tqg`): (ρ, T, x_H+, x_H2, q_1 … q_G, s, t_c) with q_g = c u_g / c u_g(start
  of step), s the LW shielding factor (§18.2) and t_c = T_c/T_c(start). All are functions of the iterate's unknowns, so the Jacobian has the
  derivatives of every photo-rate with respect to every group energy of the zone. Nothing is lagged.
* **Photo list** (H⁻ detachment, H₂⁺, He, He⁺, Li, the excited levels): `ChemNet.photorates_mgq`: R = R_static(CMB) + Σ_levels (g_l/Z)
  e^{−E_l/kT} Σ_g c u_g Q_{l,g}(T_c), Q_{l,g} = ∫_g σ_l B_ν(T_c)/(hν) dν / ∫_g B_ν(T_c) dν tabulated in T_c per group (`lj_gtables`; in the
  limit c u_g = 4σT⁴ b_g(T) the sum is the blackbody rate: thermalised zones k ≤ 24 give group/grey = 0.994–1.001, §18.5). The stimulated
  part of the Milne recombination takes the dilution of the group that holds the threshold.
* **Three-level H atom**: Balmer-continuum photoionisation β and Lyα pumping P12 from the dilution of the groups that hold those bands
  (`MGROLE`), at the iterate.
* **H(1s) ionisation and ground-state recombination**: the photon-conserving pair of §18.3 (two network reactions, rates at the iterate's T).
* **H₂ Lyman–Werner dissociation**: the photon-conserving closure of §18.2.
* **Photo-heating**: there is no separate heating term. The gas row is the total-energy row; each group row removes the absorbed energy from
  the group and returns the emitted energy, and the chemistry carries the binding energies. `lwheat!` (the grey stack's explicit LW heating)
  is off under MGROUPS; the LW group's absorbed energy is split into the share that stays in the gas (binding + 0.4 eV kinetic) and the
  fluorescence share that goes to the group below the LW band.
* **NLOIT opacity composition** is taken at the iterate's group fields (the same `cpl_tqg`), so opacity, emissivity and rates of a zone are
  functions of one state.
* `MGROUPS` now requires `SLIMP=2` (the chemistry's radiation at the iterate) and stops otherwise.

### 18.2 H₂ Lyman–Werner band: one closure for the rate and the group's energy

Sources (each read from the paper, `mb/lit/`): rate per molecule k = 1.1e8 F_ν(12.87 eV) s⁻¹ with F_ν = 4πJ_ν (Abel, Anninos, Zhang & Norman
1997, 1997NewA....2..181A, their k27); shielding f_sh(N, T) = 0.965/(1 + x/b_5)^1.1 + 0.035 e^{−8.5e-4 √(1+x)}/√(1+x), x = N/5e14 cm⁻²
(Wolcott-Green, Haiman & Bryan 2011, 2011MNRAS.418..838W, eq. 10: Draine & Bertoldi 1996, 1996ApJ...468..269D, eq. 37 with exponent 1.1);
dissociation probability per absorption ≈ 0.15 and ⟨hν⟩ = 12.4 eV (DB96).

The brief asked for σ_eff = −d ln f_sh/dN in the LW group's energy opacity. That form does not conserve photons: the energy a column
removes must equal the dissociations it causes. *Deviation, reported:* with J(N; T) = ∫_N^∞ f_sh dN′ (closed form, `mg_fshJ`) the band
energy that an infinite column can still use is ∝ J, so

    d ln(c u_LW)/dN = −f_sh/J ≡ −σ_eff,      c u(N) = c u(0) J(N)/J(0),      k = 1.1e8 (c u φ) f_sh J(0)/J ≡ k_unshielded(c u) · s

with φ = B_ν(12.87 eV, T_c)/∫_LW B_ν dν. The group value is the attenuated field and the rate is computed from it; every dissociation removes
e_d = Δν_LW/(1.1e8 J(0)) of band energy and nothing else removes any. κ_H2 = x_H2/μ_H · φΔν f_sh/J enters the LW group's energy opacity
(and χ); the share f_gas = min(1, 4.88 eV/e_d) of the absorbed energy stays in the gas, the rest (fluorescence) is emitted into the group
below the LW band. The column N is the smaller of the static column from the photosphere and the Sobolev column n_H2 b/|du/dr|; only the
zone's own x_H2 carries derivatives (the column is non-local: an inexact Newton column, exact residual).

Limiting cases (`mb/p2c/lwtest.jl`):

| check | result |
|---|---|
| −dJ/dN ÷ f_sh (finite difference) | 1.000000 |
| σ_eff(N → 0) | 2.19e-17 (100 K), 1.82e-17 (1000 K), 1.24e-17 cm² (8000 K); 1.0e-27 at N = 1e26 |
| s = f_sh J(0)/J at 100 K | 0.29 (N = 1e15), 5.2e-3 (1e17), 2.6e-5 (1e21), 4.6e-11 (1e26) |
| e_d, f_gas | 75.3 eV, 0.065 (30 K); 72.0, 0.068 (100 K); 59.6, 0.082 (1000 K); 50.3, 0.097 (3000 K); 40.8, 0.120 (8000 K) |
| DB96: ⟨hν⟩/p_diss | 12.4/0.15 = 83 eV: e_d of the closure is 0.5–0.9 of it (the fit's J(0) depends on b) |
| slab, T = 1000 K: energy removed per dissociation | 59.619 eV = e_d (identity) |
| slab attenuation, zone-centred/zone-edge vs exact J(N)/J(0) | N = 5e20: 0.443/0.405 vs 0.390; N = 1e24: 0.0786/0.0441 vs 0.0329 |

Caveat: the Sobolev column needs the velocity gradient of the iterate; in a static atmosphere it is the static column. WG11's fit is for
a static slab; no Doppler-shift correction of the shielding beyond the Sobolev cut is made.

### 18.3 H(1s): a photon-conserving ionisation / ground-state-recombination pair

The group rows exchange *energy* with H(1s): absorption c E_g n_1 S1/SB and Milne emission 4π n_e n_p λ_e³ s1_g(T) (σT⁴/π) X_g(T). The network
needs photon *numbers*. With the sums over the opacity grid's nodes of group g (σ_1s the grid's own cross-section, stimulated factor of the
gas temperature, in-group shape B_ν(T_1s), T_1s = max(T_c, MGTMIN)),

    S1 = Σ σ_1s (1 − e^{−hν/kT}) B_ν w,   SN = Σ σ_1s (1 − e^{−hν/kT}) B_ν w/(hν),   SB = Σ B_ν w,   ε̄_g = S1/SN,

both sides are the row's energy terms divided by the same mean photon energy ε̄_g:

    k_ion = Σ_{g ≥ H} c u_g SN/SB,          α_1 = Σ_{g ≥ H} 4π λ_e³ s1_g(T) (σT⁴/π) X_g(T) SN/S1

(`mg_kion`, `mg_arec`, reactions `mg_h1s_reactions` appended to the three-level network, switched per zone by `env.mgq.h1`: star-lit, not
thermalised, not TL3DEEP-deep). Then (ionisations − ground-state recombinations) × ε̄_g is the group's net energy exchange with H(1s),
identically. Where the group is opaque and its row is in on-the-spot balance the pair cancels exactly whatever T and T_c are, and each net
ionisation costs the transported field ε̄_g. It replaces the first 2c form (photon count with B(T_c) on the grid over the analytic band
fraction; recombination coefficient frozen at the start-of-step T), whose two sides were counted with different weights.

Limiting cases (`mb/p2c/h1test.jl`; 138 grid nodes in the ionising group; network H(1s) threshold 13.598 eV):

| check | result |
|---|---|
| α_1(T) at T_c = T against the Milne integral of the network's σ_1s (fine quadrature) | 0.980 (3000 K), 0.987 (5000), 0.992 (8000), 0.9936 (1e4), 0.9968 (2e4), 0.9988 (5e4), 0.9997 (1e5) |
| the same against the network's case A − case B | 1.018, 1.0012, 0.9977, 0.9973, 0.9976, 0.9985, 0.9991; α_1(1e4 K) = 1.580e-13 cm³ s⁻¹ |
| detailed balance in J = B_ν(T): k_ion λ_e³ e^{χ/kT}/α_1 | 1.00000000 for 3000–1e5 K |
| star light T_c on gas T: k_ion per c u against fine quadrature | 0.9869 (300 K, 5000 K), 0.9912 (5000, 7500), 0.9980 (8000, 3e4), 0.9998 (1e4, 1e5) |
| mean photon energy ε̄, mean cross-section | 13.98, 14.19, 15.91, 19.92 eV; 5.63e-18, 5.44e-18, 3.62e-18, 1.10e-18 cm² |
| closure: (absorbed − emitted)/ε̄ against the network's net rate, four states | relative difference ≤ 1.7e-16 |
| d ln α_1/d ln T (ForwardDiff) | −0.56 (5000 K), −0.67 (1e4 K) |

The 1–2 % at 3000–5000 K is the opacity grid's quadrature of the steep Wien tail (§17); it is the same on both sides of the pair. The sums
are scaled by e^{hν_L/kT_s} (ForwardDiff's quotient rule divided by an underflowing square otherwise: NaN at step 0, first attempt of t_mb14).

Approximation: one photon energy per group. The gross α_1 differs from the Milne value by ε̄_em(T)/ε̄_g(T_1s) (a few % for |T − T_c| ~ 1e3 K);
this cancels on the spot. He and He⁺ ionisation go through the photo list and have no such pair: recombinations to the He ground states
do not emit into the He groups (case B for He, as in the grey stack).

### 18.4 The first-step transient, and its cause: the opacity state was not restored at restart

The first 2c runs produced a burst in the first step after the restart. Record of what was seen and what it was:

| run | tree | first accepted Δt | zones 27–31 after the first steps |
|---|---|---|---|
| t_mb11 | 2c, frozen α_1 | 3427 s | T = 242–300 K, x_H2 0.28–0.47, W_ion 3.9e4; photosphere index 30 → 34, L 2.4e37 → 1.6e37 erg/s |
| t_mb12 | same, first Δt capped at 25 s | 25 s | zone 27: T 3278 K, x_H+ 2.2e-3, W_ion 3.1e4; F_ion/(cE_ion) = 1.3–12 in zones 27–33; 12 steps, 5 Newton failures |
| t_mb10 | same, 120 steps | | no recovery: 32 Newton failures; limiting variables x_H2 39, E_opt 33, x_H+ 23, E_LW 19 |
| t_mb13 | same, first Δt ≤ 0.05 s | | Newton diverges down to 7.6e-7 s |
| t_mb14 | + the pair of §18.3 | 857 s | zone 27: T 2295 K, x_H2 0.23, x_H+ 1.0e-3, W_ion 4.0e4: the burst persists; 30 steps, 8 Newton failures, L rms 60 % |
| t_mb17 | + restart fix | 857 s | zone 27: T 4724 K, x_H+ 8.2e-5, x_H2 2.8e-5, W_ion 6.9, W_LW 7.6: no burst; L rms 0.71 % over 30 steps |

Diagnosis (temporary print of the group formal solution's inputs in the first calls, t_mb14): in the first step the ionising group had
χ = 531, 121, 44.5, 0.86, 1.4e-3, 6.5e-4 cm² g⁻¹ in zones 26–31 — the *grey* opacity; the true n_1 σ_1s/ρ is 2.6e6 — K_1 = 0, tie weights
0.5–1 and h = 0.76–0.87 from zone 30 out: the ionising and LW groups were transparent and streaming, in an atmosphere where their mean
free path is 1e-9 of a zone. Cause: `nlo_it` returns the table opacity and a default group record (every group = the grey opacity)
for a zone without an NLOIT state `NLOST[k]`. That state is written by the end-of-step chemistry and, at a restart, by `nlost_restart!`,
which restored it only where `NLOPC[k] !== nothing` — and under NLOIT nothing ever assigns NLOPC. So after **every** restart the first
step ran all network zones on table opacities. With the group fields feeding the chemistry inside the solve, a transparent ionising group
(E_ion carried from the photosphere at c) ionises and dissociates the atmosphere in one step.

Fix (MGROUPS only): `nlost_restart!` restores the state of every network zone that has a three-level record with its chemistry part; the
opacity cache is reset when the groups are installed (the restart evaluates the opacities once before the groups exist; that evaluation
takes the grey means). With it the first group formal solution has χ_ion = 2.0–2.7e6 cm² g⁻¹ and tie weight 0 in zones 26–33 from call 0.

**The same defect is in the grey stack and in production** (the first step after every restart, i.e. every SEG = 1000 steps of z100mm,
uses table opacities in the network zones). It is not changed here because the grey path must stay bit-identical in this round; the fix
is the one condition in `PopIIIMaterial.nlost_restart!` (drop the `NLOPC[][k] === nothing` test). Reported to the PI.

What is *not* separated: the pair of §18.3 without the restart fix does not remove the burst (t_mb14); pair + restart fix does (t_mb17);
the restart fix with the first 2c rate form was not run. The earlier explanation of the burst by a loop gain ≠ 1 of the on-the-spot
cycle (the rate form's inconsistency is real: 3–10 % between the two sides) is therefore not shown to have been its cause.

### 18.5 Group-field rates against the paths they retire

One record of t_mb17 (step 14429, settled; `mb/p2c/ratecmp.jl`). Grey path: W = max(c(E − E_cmb), F)/4σT_c⁴ capped at 1 (STARLIGHT with
SLWFLUX) times B_ν(T_c), LW with `SLSHIELD=sobolev`. Group path: as above. W_g/W is the group's dilution over the grey one.

| zones | T [K] | W_g/W: IR, optical, LW, ionising | H⁻ detachment group/grey | H(1s) ionisation [s⁻¹] group / grey | H₂ dissociation [s⁻¹] group / grey |
|---|---|---|---|---|---|
| 15–24 (thermalised) | 7.6e4–1.1e4 | 1, 1, 1, 1 | 0.994–1.001 | 8.148e6 / 8.148e6 … 7.466e2 / 7.471e2 | — |
| 27 (first zone above the photosphere) | 4799 | 0.93, 1.0, 6.2, 5.8 | 1.012 | 1.6e-5 / 2.8e-6 | 0 / 0 |
| 30–39 | 2060–1630 | 0.81–0.85, 0.95–1.0, 4e-4, 0.7–1.2e-4 | 0.95–1.04 | 2.4e-13 … 3.2e-15 / 3.5e-9 … 2.6e-11 | 5.9e-22 … 1.2e-23 / 5e-31 … 3e-27 |
| 42–66 | 1461–673 | 0.66–1.2, 0.87–1.0, 1.4e-5–4.2, 7e-7–2e-4 | 0.87–1.00 | 6e-17 … 9e-21 / 3.7e-12 … 4.8e-17 | 8e-25 … 3e-20 / 1e-32 … 1e-69 |
| ≥ 69 (grey E_r < E_cmb) | 546–190 | optical 5e-2 → 1e-13 | 0.05 → 0 | 1e-20 / 3e-18 … 1e-15 | 1e-24 … 1e-45 / 3e-24 … 4e-18 |

Reading: (i) where the field is thermal the group rates equal the grey ones to the tables' accuracy. (ii) H⁻ detachment in the atmosphere
agrees to 5–13 %: the optical group is the grey field there. (iii) The grey path assumed the *undiluted-shape* Planck tail of T_c in the
ionising and LW bands (W of the bolometric field): it overestimates the H-ionising flux in the atmosphere by 4–7 orders of magnitude
against the transported field (W_ion/W ~ 1e-4–1e-6: the photons are absorbed in the first zone) and puts W = 1 where zone 27 really has
W_ion ≈ 6 (the gas is hotter than the radiation's colour). (iv) H₂ dissociation: both are negligible at this epoch (≤ 3e-20 s⁻¹); the group
field gives a small, transported LW field with the photon-conserving shielding, the grey path the Sobolev-shielded Planck tail. (v) In the
zones where the grey solution has E_r < E_cmb the grey path's SLWFLUX floor (W from the flux) kept a star-light rate (H⁻ 1e-6–0.1 s⁻¹)
that the group fields do not have: the optical group there is the draining restart reservoir of §14, not star light. This is the
outer-cloud reservoir defect that the energy-formulation work owns; from the IC it does not arise.

### 18.6 Behaviour

200 steps from the checkpoint with 672c2fd (`t_mb18`, MGROUPS=4) against stage 2b (`t_mb06`):

| | 2b `t_mb06` | 2c `t_mb18` |
|---|---|---|
| Newton failures per 50 steps (sum) | 31, 9, 10, 9 (59) | 12, 29, 32, 27 (100) |
| L(1.5 r_ph): median, rms | 6993 L☉, 0.47 % (20 records) | 6219 L☉, 0.32 % (4 records) |
| r_ph median | 115.64 R☉ | 115.68 R☉ |
| T_eff(L, r_ph) | 4908 K | 4766 K |
| Δt median of the records | 7.2e3 s | 1.07e4 s |
| wall time per step, second hundred | 2.96 s | 10.75 s |
| allocation per 100 steps | 430 GB | 1852 GB |

The first-step burst is gone (12 failures in the first 50 steps against 31), the photosphere and the luminosity are as quiet as in 2b.
The two numbers that are worse have causes outside the physics of this stage; both were found on this run and are repaired in the next
commit (§19.3, §20.1):

* *Cost.* The H(1s) pair of §18.3 summed over the opacity grid through an untyped reference to it (`G2Opacity.FAST` is a `Ref{Any}`):
  137 µs per rate, in every network evaluation of every star-lit zone. Behind a function barrier and over the group's own node range
  the same sum takes 2.9 µs (§19.3).
* *Newton failures.* The error estimate of the time step was zero in 8 of this run's 10 trace lines (`err` 1e-16 … 1e-13 against
  0.005–0.014 when it works): without an estimate the controller raises Δt five-fold after every accepted step until the Newton
  iteration fails, here every second step. Cause and repair: §20.1. Stage 2b had the same defect in 2 of its 10 trace lines.

Six groups (`t_mb20`, 672c2fd, `MGROUPS=6`, edges 0.7551, 11.2, 13.59, 24.59, 54.42 eV; stopped by hand after the record of step 14430
to free its cores): runs; 18 Newton failures in its ≈ 35 steps (four groups, `t_mb17`: 8 in 30); L(1.5 r_ph) 6137 L☉, r_ph 116.1 R☉,
T_eff 4741 K. At a 4540 K photosphere the helium groups hold nothing: E_g/E_r = 6.6e-23 (He I) and 4.4e-55 (He II) in zone 27, He II
at the floor (1e-150) in the outer cloud. The six-group configuration is exercised by this run, not validated: that needs a photosphere
above ≈ 2e4 K.

Grey bit-identity of the 2c tree: `t_mb19` (MGROUPS unset, 30 steps) tstate md5 246c3b436a9e423b0c6fafc6710cfec4, aux d540837fc3007163e0317e84e6cc0c24: identical to the reference (`t_mb15`, `t_mb05`).

### 18.7 Limitations of this stage (all stated, none tuned)

1. Group-field rates act in the zones that have a star-light record (`SLSTAR`, outside the τ = 2/3 zone of the step's setup); LW shielding
   columns start at the start-of-step photosphere index, and the colour temperature rule is the grey stack's SLBLEND/SLEB. Lyα pumping and
   the Balmer-continuum rate are exponentially sensitive to T_c (the in-group shape).
2. The column of the LW closure enters the Jacobian as a value; zones whose species are not unknowns use the start-of-step x_H2.
3. Photons of the LW and ionising groups absorbed by the n ≥ 2 bound–free continuum are removed as energy but are not counted as
   ionisations of those levels beyond the three-level atom's Balmer term. All LW fluorescence goes to the group below the band; the LW
   group has no H₂ emission term.
4. He: no ground-state recombination emission into the He groups.
5. Table (equilibrium) zones carry the grey opacity in every group (default record). They are optically thick in every group.
6. The emission mean switches its weight from B_ν(T) to B_ν(max(T, MGTMIN)) where the group's Planck sum underflows (T ≲ 255 K for the
   ionising group): a few-% discontinuity of a term that is ~1e-200 there. Below MGTMIN = 3000 K the H(1s) absorption shape is B_ν(3000 K);
   the row's LTE balance for the ionising group is then off by a few % at T < 3000 K, where b_ion ~ e^{−52}.
7. The restart partition of a grey checkpoint is far from the on-the-spot balance in the first step (first Δt 857 s, then growth).

### 18.8 Removable after stage 2c (not deleted in this round: outside the multigroup files)

With MGROUPS as the production path these grey star-light parameters have no function; evidence in §18.5:

| switch | what it was | status under MGROUPS |
|---|---|---|
| `STARLIGHT` dilution W, `SL3`, `SLBLEND`, `SLEB` | bolometric W × B_ν(T_c) for every band | W unused; T_c rule still used for the in-group shape (keep `SLBLEND/SLEB` until the shape comes from the groups) |
| `SLWFLUX` | W from max(c(E − E_cmb), F) | unused (group energies) |
| `SLIMP=0,1` | lagged / partially implicit W | unused; `SLIMP=2` is required, becomes the only path |
| `SLSHIELD` (`sobolev`, …), `lwheat!` | LW shielding and heating of the grey path | unused (§18.2) |
| `LOCALJ`, `LOCALJWMIN` | local J for the photo list | unused (`photorates_mgq`); the single `ljW` per zone was one dilution for all bands |
| `NLOPC` test in `nlost_restart!` | restart of the NLOIT state | defect (§18.4): drop the test |
| `W.cpQ`, `W.cpY` | workspace of an earlier coupling | stale (no reader) |

## 19. Switch audit: one code path (8076ce0)

Every switch that the multigroup stages introduced was read and given one of three verdicts: it is the only behaviour (switch and dead
branch deleted), it is a documented physical or numerical parameter, or it was a failed experiment and is gone. After this commit the
multigroup files (`MGOpac.jl`, `MGRad.jl`, the `mg_*` functions of `popiii_m2c.jl`) read exactly one environment variable, `MGROUPS`.

### 19.1 Verdicts

| switch | verdict | evidence | what the code does now |
|---|---|---|---|
| `MGROUPS` (unset or 0) | stays: the one switch | grey bit-identity (19.3) | no multigroup call is made |
| `MGROUPS=4`, `=6`, `=e1,e2,…` | stay | 4: every run of §10–§20; 6: `t_mb20` (§18.6) | 4 = IR, optical, LW, ionising; 6 = + He I, He II edges; an edge list in eV is checked by `mg_roles!`: it must contain 11.2 eV and the H edge, with a group below the LW band |
| `MGROUPS=3` | removed | no separate ionising group: the LW closure (§18.2) and the H(1s) pair (§18.3) each need a group of their own | error message |
| `MGROUPS=7`, `=8` | removed | never run; Balmer and Paschen edges can be given as an edge list | error message |
| `MGVEF=0` | removed (`MGVEF=1` is the only behaviour) | test 6 (§10) and §13: the minor groups need the factors and tie weights of their own optical depth | per-group formal solutions always; `MGVEFOK` only says whether the first one has run |
| `MGSOLVER=penta` | removed (band is the only solver) | test 7 (§10): `t_mg23` diverged in its first step; the block solver pivots only inside a block | `JuliaSolver.matslv!` always |
| `MGTMIN` | numerical parameter, now a constant (3000 K) | §4; limitation 6 of §18.7 | `const MGTMIN = 3000.0` |
| `MGMILNE`, `MGN2BF` | only behaviour since 672c2fd | §13, §14 | no switch |
| `MGMILNET`, `mg_ratios!` (lagged group ratios) | removed in stage 2b (e88345e) | §17 | group means at the Newton iterate |
| `TIESMOOTH=ε` (smooth ramp for SLABTIE's max(h, 0)) | removed: no effect | test 9 (§10): `t_mg22`, Newton failures 18, 19, 18 per 100 steps against 18, 19, 19 | `st_hdonor` has the one form (the eight deleted lines in `TitanResidFast.jl` are the switch and its ramp; the row is unchanged) |
| restart-partition variants (excess at T_CMB; continuous split capped at L/4πr²c) | were removed as code in e8d0b3b | §14: both failed the first step (`t_mg40`–`t_mg43`) | one partition; comment points here |
| "Newton in E_g" update with `MGCFL = 1e-12` | was reverted in stage 1 | §10 (`t_mg17`, `t_mg18`) | unknown is ln E_g; the comment block is replaced by a pointer |
| `MGCLAMP`, `MGCFL`, `MGEFL` as `Ref`s | constants | never set anywhere | `const` (19.2) |
| `MGNEWTON` | deleted | no reader, no writer | — |
| `EDIAG=1`, `=2` | stays: passive diagnostic | trajectories with and without it are bit-identical (test 4, §10) | total-energy rows of every converged stage → `ediag.csv` (and per zone → `ediagz.jls`) |
| `HPON`, `MGHPLUS` | stays: passive diagnostic | needed for the outgoing half-moment flux of the IonFS gate (§20) | stored by the group formal solutions, written to the record |
| record `mg_rec.jls` (`SNAPEVERY`) | stays | every analysis of §13–§20 reads it | one record per snapshot |

`refilter_mg!` (`Trbdf2.jl`, §20.1) is not a switch: with MGROUPS the second filter of the error estimate takes the exact image of
the estimate; the grey path keeps its finite difference, bit-identical.

Sections 5, 10, 11, 13 and 14 above describe `TIESMOOTH`, `MGSOLVER`, `MGVEF`, `MGMILNE` and `MGN2BF` as switches: that is the history; the
switches no longer exist.

### 19.2 Numerical parameters that remain (all constants, none read from the environment)

| constant | value | role | what happens beyond it |
|---|---|---|---|
| `MGCLAMP` | 3 | largest correction of ln E_g per Newton iteration | larger steps of a group that is 1e-20 of E_r overshoot (§10) |
| `MGEMIN` | 1e-150 | floor of E_g/E_r after an update | an underflowed group makes the matrix singular |
| `MGCFL` | 1e-3 | weight E_g/(E_g + MGCFL·E_r) of a group's correction in the convergence norm | a group below 1e-3 of the total does not decide convergence |
| `MGEFL` | 1e-3 | the same floor in the TR-BDF2 error norm | a group below 1e-3 of the total does not set Δt |
| `MGBFLOOR` | 1e-200 | floor of a group's Planck fraction | keeps ln E_g finite at the initial partition |
| `MGCUFL` | 1e-60 erg cm⁻² s⁻¹ | floor of c u_g in the ratios q_g = c u_g/c u_g(start) | 1e-240 gave 0·∞ (§18) |
| `MGTMIN` | 3000 K | floor of the in-group shape temperature of the absorption means | below it the ionising group's Planck sum underflows on the grid |
| `G2Opacity.LWSTRIDE` | 32 | every 32nd node of the LW band's Rayleigh-wing grid | §16 |

`MGCFL` and `MGEFL` are the two that touch the science: a transition in a group that carries less than 1e-3 of the local radiation energy
(the ionising and LW groups outside the photosphere, today) neither blocks convergence nor limits the step through the *radiation*
norms. It still does both through the species rows: the photo-rates feed x_H+ and x_H2, which are unknowns with their own tolerance, and
those are what limit Δt in the runs of §18 and §20.

### 19.3 Verification

* *The audit changes nothing with MGROUPS=4.* `t_mb21` (audited tree, 30 steps from the checkpoint) ends on the same state as `t_mb17`
  (672c2fd): aux md5 3d3839d04242a4e40c7cf59aaf5d68bf, uncompressed tstate md5 d82e3f6fb12bea2eb25d0cf770f9d518 in both (the `.gz`
  files differ in their headers only).
* *Grey bit-identity* (MGROUPS unset, 30 steps, `t_mb24`, tree of this commit): aux md5 d540837fc3007163e0317e84e6cc0c24, uncompressed tstate md5
  246c3b436a9e423b0c6fafc6710cfec4: identical to the reference (`t_mb19`, `t_mb15`, `t_mb05`).
* *Cost of the H(1s) pair.* `G2Opacity.FAST` is a `Ref{Any}`: the sums of `mg_h1s` over the grid's 484 nodes ran through dynamic
  dispatch, 137 µs per `mg_kion` call, in every network right-hand side and Jacobian of every star-lit zone; 672c2fd was 3.6 times
  slower per step than 2b for that reason (§18.6). The sums are now behind a function barrier (`_mg_h1s`) and run over the group's own
  contiguous node range (the grid ascends in ν; per group 210, 127, 9, 138 nodes): 2.9 µs per `mg_kion`, 5.7 µs per `mg_arec`
  (8.0 and 16.3 µs with 12 partials). Same terms in the same order: the table of §18.3 is reproduced to every printed digit and the
  30-step state above is bit-identical. Measured cost of the final code: §20.5.

### 19.4 Removable outside the multigroup files (listed, not deleted)

The table of §18.8, plus `SLIMPDBG` (`TitanResidFast.jl`, `PopIIIMaterial.jl`: debugging prints of the SLIMP=2 bring-up, off by default).
All of them are grey star-light parameters or leftovers that MGROUPS does not read; deleting them changes the grey stack and belongs with
the decision to make MGROUPS the production path. One more, found in §20.1: `CONV=1e-3` in the runs' `run.env` is read by
`popiii_m1.jl` and `s5_run.jl` only, not by `popiii_m2c.jl` — the production runs iterate to TITAN's default 1e-5 and the entry
suggests otherwise; remove it from the env files (or read it, which changes every run).

## 20. Validation of the final configuration (8076ce0, bce234e)

Tree `mg_trees/wip20` = commit 8076ce0 (§20.1–20.3, 20.5, 20.6); tree `mg_trees/wip25` = commit bce234e, which adds the line-cooling
repair of §20.4 (at this checkpoint it changes the solve by < 0.1 L☉ of line emission in zones 1–27 and the diagnostic by 640 L☉) and
with which the 500 steps were repeated (§20.2). All checkpoint runs: z100mm checkpoint of step 14400 (t = 237 841 yr, 100 zones, photosphere zone 26),
production physics, `MGROUPS=4` and nothing else, 8 threads.

### 20.1 The time-step error estimate vanished under MGROUPS: cause and repair

*Symptom.* Stage 2c as committed (672c2fd, `t_mb18`) had 100 Newton failures in 200 steps, and `err` of the accepted steps was
1e-16 … 1e-13 in 8 of the 10 trace lines. A diagnostic copy of the tree (`wip19d`, a print in `refilter!`; run `t_mb22`, 100 steps, every
step traced): the estimate is below 1e-9 in **53 of 100 steps**, from the first step on; 40 Newton failures.

*Cause.* TR-BDF2's error estimate is filtered twice (Hosea & Shampine 1996, Appl. Numer. Math. 20, 21, §6; `Trbdf2.jl`): Est =
(I − hdJ)⁻¹ est, then EST = (I − hdJ)⁻¹ Est. The second solve needs the image of Est in the conserved combinations, ΔQ = Q_y·Est. The
code took it by a finite difference, (Q(y + ε Est) − Q(y))/ε with ε = min(1, 1e-3/max|Est|), max over all unknowns. The group unknowns
are corrections to ln E_g. In the molecular cloud (zones 48–74 at this checkpoint) H₂ absorbs the LW group, and H the ionising group, down
to the floor 1e-150 E_r; there the first-filter estimate of δ ln E_g is 1e43 … 1e133 (a floor value has no meaningful logarithmic
error; the weighted norm gives these entries zero weight, so they are harmless *in the norm*). But they set ε = 1e-47 … 1e-137: y + ε Est
equals y in floating point, the difference is exactly zero, EST = 0, and the controller is told that the step has no error. It then
raises Δt five-fold per step until the Newton iteration fails, and quarters it. The same happened in 2 of the 10 trace lines of stage 2b
(`t_mb06`), i.e. the defect is as old as the logarithmic group update (stage 1); the Newton-failure counts of §10, §13 and §17 contain it.

*Repair* (`refilter_mg!`, used whenever MGROUPS is on): the image is taken exactly, with one evaluation of the residual's state in dual
numbers that carry Est as the single direction, ΔQ_k = ∂Q_k/∂y · Est. No step size, no cancellation; `combos` is generic in the number
type for this. This is the general form of what the finite difference approximated, not a guard on the group entries. The grey path
keeps its finite difference so that it stays bit-identical to production (`t_mb24`: 30 grey steps, final state identical to the
reference). Recommendation to the PI: let the grey path use the exact image as well (one code path; the grey trajectory then changes at
round-off level, which is why it was not done here).

*Result* (`t_mb23`, 200 steps, every step traced):

| | 672c2fd `t_mb18` | 8076ce0 `t_mb23` | grey (`t_mg13`) |
|---|---|---|---|
| steps with err < 1e-6 | 8 of 10 traced | **0 of 199** (first step after a restart has no estimate) | — |
| err of the accepted steps (p10, median, p90) | — | 0.0076, 0.0117, 0.018 | — |
| limiting variable | — | x_H2 192 steps (zone 28), x_H+ 7 | — |
| Newton failures per 50 steps | 12, 29, 32, 27 (100) | **10, 9, 9, 9 (37)** | 18, 19, 19 per 100 |
| Δt (p10, median, p90) | median 1.07e4 s | 5.7e3, 9.3e3, 2.0e4 s | — |
| L(1.5 r_ph) median, rms | 6219 L☉, — | 6208 L☉, 0.39 % | — |
| r_ph, T_eff(L, r_ph) | 115.68 R☉, 4766 K | 115.66 R☉, 4764 K | — |

The multigroup run now fails as often as the grey run (18.5 against 18–19 per 100 steps). The first-step burst of stages 2a/2b (31
failures in the first 50 steps of `t_mb06`) is gone as well: 10.


*What limits Δt now: the Newton iteration, in three separable ways.* The iteration stops at `dmax ≤ 1e-5` within 25 iterations
(`newton!`, `Trbdf2.jl`; the `CONV=1e-3` of the runs' `run.env` is not read by `popiii_m2c.jl` — only `popiii_m1.jl` and `s5_run.jl`
read it — so the runs iterate to TITAN's default 1e-5, as the failed iterations at 1.4e-5 below show; a dead setting, §19.4). The measure
is the base stack's max(|δr/r|, |δm/m|, |δρ/ρ|, |δT/T|, |δE_r/E_r|) plus the species' plus the groups' (`mg_dmax!`); u and F_r are not
in it. A copy tree with both parts printed separately (`wip20d`, runs `t_mb27`, `t_mb33`, `t_mb36`) gives:

1. *At the checkpoint: the base stack's photospheric stall, as in grey.* 100 steps of `t_mb27`: 17 iteration-limit failures; in all 17
   the base measure is the larger one and the group measure is 0.33–0.345 of it (e.g. 8.1e-5 / 2.8e-5 at Δt = 1.85e4 s; 1.4e-5 /
   4.9e-6). The stalled unknown is x_H+ of zone 26 (the photosphere) in 34 of 37 failures of the multigroup run and 74 of 75 of the
   grey run; the corrections oscillate at ≈ 3e-5 against the 1e-5 tolerance. The groups add nothing to it: 18.4 failures per 100
   steps against 18.75 grey (§20.2).
2. *At a restart from a grey checkpoint and at the first step from the initial conditions: an exactly singular matrix.* 2 failures in
   `t_mb27` and 1 in `t_mb33` are `LAPACKException(1766)` / `(1768)` from `gbtrf`: zero pivots in the F_3 and F_4 columns of the last
   ghost block. The matrix itself is well formed (dump in `t_mb35`: ghost rows −1, +1), but the groups are empty there: E_3 = 6.7e-158
   erg cm⁻³, nom(F_3) = 1.1e-50 against cE_3 = 2e-147, so within the same group's rows the ln E_g and F_g columns differ by ~100
   orders of magnitude (row scales 1.5e157 and 9.0e49), and an entry of column 1768 two blocks further in is 1.3e-36 of its row's
   maximum. Partial pivoting then meets pivots at round-off level or exactly zero. The step is repeated at Δt/4 and Δt/16 and
   then passes (1.37e4 → 3.4e3 → 8.6e2 s at the checkpoint), and the groups relax within the first steps.
   *Tried and not in the code* (negative result): at a grey restart the partition gives the empty groups F_g = F_r b_g(T), i.e.
   |F_g| ≫ cE_g by 97 orders; limiting every group's flux to c·½(E_g,k−1 + E_g,k) and giving the cut part to the group that
   holds the energy (copy tree `wip26`, run `t_mb40`) leaves the two failed attempts exactly as they were (divergence at the first
   iteration, the same 1.37e4 → 3.4e3 → 8.6e2 s; last corrections 1e13–1e17 against 1e9–1e12 without). The unrealisable fluxes are
   therefore not the cause; what remains is the emptiness itself (E_g 150 orders below E_r in the outer zones, where the grey
   field has no excess over the CMB). Cost: two rejected attempts once per restart from a grey checkpoint; open.
3. *From the initial conditions: the centre of the collapsing core, in grey and multigroup alike* (§20.6). In the early collapse
   (`t_mb33`, `t_mb36`, Δt = 1e10–1e11 s) 25 of 25 iteration-limit failures end with the group measure above the base measure, the
   base measure already below 1e-5 in 22 of them (2.3e-9 / 2.5e-5; 4.9e-11 / 1.6e-5); the worst group is always group 1 — the one
   that holds E_r — in zones 6–12, with δ ln E_1 = 1.2e-5 … 5.8e-5. The simplest reading (not verified iteration by
   iteration) is that this is not a separate failure mode: E_r is updated linearly and E_1 by exp(δ), so a correction δ of ln E_1
   leaves ½δ² in the linear sum row E_r − Σ_g E_g, which the next iteration removes from ln E_1 alone; a last correction of
   1e-5–1e-4 with E_r converged would then mean that the iteration before it still moved E_r by ~1e-2 — the iteration had not
   finished in 25 iterations and the logarithmic group variable is one iteration behind the base variable. Two repairs of the
   linear solve, tried on the assumption that it was solve error instead, changed nothing, and neither did 50 iterations instead
   of 25 (§20.6): the iteration stalls, it is not slow.

### 20.2 500 steps from the checkpoint

`t_mb26` (`MGROUPS=4 EDIAG=1 SNAPEVERY=10`, steps 14400–14898, 5.21e6 s of model time), against the grey run and stage 2b:

| | grey `t_mg13` (400 steps) | 2b `t_mb06` (200 steps) | final `t_mb26` (500 steps) |
|---|---|---|---|
| Newton failures per 100 steps | 18.75 | 29.5 (19 after the first 50 steps) | **18.4** (19, 18, 19, 18, 18) |
| steps rejected by the error estimate | — | — | 0 |
| variable with the largest error estimate | — | — | x_H2 in 470 steps (zone 28), x_H+ in 29 (err as in §20.1) |
| Δt median over the records | 1.15e4 s | 7.2e3 s | 1.15e4 s |
| Δt of the failed attempts (median; range) | 1.71e4 s; 0.58–2.97e4 | — | 2.58e4 s; 2.16–3.64e4 |
| L(1.5 r_ph) median; rms | 6507 L☉; 0.7 % | 6993 L☉; 0.47 % | **6233 L☉; 0.71 %** (6124–6336, 50 records) |
| r_ph median | 115.5–116.3 R☉ | 115.64 R☉ | 115.87 R☉ |
| T_eff(L(1.5 r_ph), r_ph) | — | 4908 K | 4764 K |
| wall time per step | 1.64–1.67 s | 2.96 s | 4.19 s (`t_mb23`; 4.35–4.64 s with EDIAG and 5× the records) |

*Repeated with the committed final code* (bce234e, `t_mb42`, same settings, 500 steps): 18.6 Newton failures per 100 steps (19, 18,
19, 19, 18, two of the 93 being the restart's first step, §20.1), L(1.5 r_ph) = 6238 L☉ with rms 0.70 % (6109–6333, 50 records),
r_ph = 115.91 R☉, T_eff = 4765 K, Δt median 1.18e4 s, 4.36–4.44 s per step, total-energy imbalance 3671 L☉ (§20.4).

No step was rejected, no run stopped, the luminosity and the photosphere are as quiet as in the grey run. The final configuration is
11 % less luminous than stage 2b at the same epoch and 4 % less than grey: with the photo-rates taken from the group fields the zones
just above the photosphere are cooler and molecular (step 14500, 2b → final: zone 27 T 4803 → 4559 K, x_H2 1.8e-4 → 2.1e-2; zone 28
3721 → 2767 K; zone 25 7579 → 8239 K). Which of the two is right cannot be decided on this grid (§20.3: zones 26/27/28 are at
4877/4559/2767 K, one zone per factor 1.7 in T).

### 20.3 IonFS gate: not met, and why it cannot discriminate at this epoch

Gate (task brief): on ≥ 4 snapshots the outgoing LW and ionising photon luminosities at the photosphere within a factor 2 of the
frequency-resolved formal solution (`ionfs_post_ram.jl`, static spherical Feautrier/ALI with scattering on the run's own structure; MG
side L⁺_g = 4πr²·4π·H⁺_g at the interface nearest r_ph, script `mg/gate.jl`). Five snapshots of `t_mb26`:

| step | IonFS L_LW/L | IonFS L_ion/L | MG L⁺_LW/L | MG/IonFS | MG L⁺_ion/L | MG/IonFS | IonFS L_LW/L without its sub-zone model | MG/IonFS |
|---|---|---|---|---|---|---|---|---|
| 14500 | 6.32e-13 | 1.28e-10 | 2.77e-10 | 439 | 4.61e-12 | 0.036 | 5.09e-9 | 0.054 |
| 14600 | 6.19e-13 | 2.30e-10 | 4.37e-10 | 705 | 1.09e-19 | 4.8e-10 | 8.50e-9 | 0.051 |
| 14700 | 6.23e-13 | 1.87e-10 | 3.74e-10 | 601 | 8.67e-20 | 4.6e-10 | 7.07e-9 | 0.053 |
| 14800 | 6.19e-13 | 1.26e-10 | 2.78e-10 | 449 | 5.80e-12 | 0.046 | 5.00e-9 | 0.056 |
| 14890 | 6.25e-13 | 1.31e-10 | 2.84e-10 | 454 | 4.67e-12 | 0.036 | 5.16e-9 | 0.055 |

**The gate is not met in either band on any snapshot** (stage 2b, §17: LW 0.36–0.42, ionising 0.16–0.21 — not met either). Nothing was
tuned to change that. The quantified reasons:

1. *The reference is undetermined to 4 dex in the LW band.* IonFS replaces the front zone by sub-points on a grey T(τ) =
   T_eff (¾(τ + ⅔))^¼ profile when that zone's half optical depth exceeds 1 (`if Lrun > 0 && τzc > 1`), and otherwise uses the zone
   temperature. In the 2b snapshots the branch was not taken (Q_LW = 3.7e39 s⁻¹); in the final-configuration snapshots it is, and the LW
   photons then leave from the τ → 0 skin at 0.84 T_eff ≈ 3640–3750 K: Q_LW = 5.3–5.5e35 s⁻¹. The same snapshots with the branch
   disabled (`mb/ifs/ionfs_post_ram_nosub.jl`, output `mb/ifs26n`): Q_LW = 4.4–7.3e39 s⁻¹, **8000–14000 times more**. The Wien-tail
   sensitivity d ln B_LW/d ln T is 19–33 across the temperature cliff of zones 26/27/28 (4877/4559/2767 K), which the grid does not
   resolve. The multigroup value lies between the two references (0.05× and 440–700×): L⁺_LW ≈ 2.3e38 photons/s, 0.4 of the blackbody
   half-flux at T(zone 27). A factor-2 gate against a reference with a 4-dex switch tests the switch, not the transport.
2. *The half-flux diagnostic of an opaque group at one interface is not a robust quantity.* The record's passive H⁺_g is not consistent
   with the moment solution it is derived from: in the LW group L⁺ (2.77e-10 L) is smaller than the net L_LW (3.36e-10 L) at r_ph, and
   cE_g/4 would give 7e-9 L (LW) and 2–4e-11 L (ionising). The ionising L⁺ at r_ph jumps between 4.6e-12 and 1e-19 of L from snapshot
   to snapshot while E_4/E_r in the adjoining zones is unchanged (5.4e-11 in zone 26, 2.7e-11 in zone 27): the interface nearest r_ph
   sits on either side of the zone where the group is absorbed. The gate quantity should be the net group luminosity through a fixed
   optical-depth surface, and the reference should come from a structure that resolves the photosphere; neither exists at 100 zones.
3. *Ionising band:* IonFS emits 9.3e37–1.6e38 photons/s from the photosphere model and all of them are absorbed in the first zone
   outside (Q_esc = 0, r_IF = r_ph in all snapshots); the multigroup net ionising luminosity at r_ph is 5–12e-20 L. Both say the same
   thing about what leaves; the ratio at the interface is dominated by point 2.

**What both calculations agree on, and what the science question needs:** nothing gets ahead of the photosphere at this epoch. The
multigroup net LW luminosity falls from 6.9e-3 L (zone 25) through 6.2e-6 (26), 3.4e-10 (27, r_ph), 5.8e-11 (28) to 7.4e-15 L (zone 29),
where x_H2 = 0.41–0.44; E_LW/E_r = 3.4e-8, 8.5e-9, 1.3e-12, 7.5e-14 in zones 26–29. The net ionising luminosity is 5.6e-20 L at r_ph
and 1.7e-25 L at zone 29. IonFS: Q_esc,H = 0, ionisation front at r_ph. The gate has to be repeated when the photosphere is hot enough
for the LW and ionising bands not to sit on the Wien tail of an unresolved cliff (T_ph ≳ 1e4 K), where the reference is well defined.
### 20.4 Conservation

**Sum identities** (all 50 records of `t_mb26`): max over zones of |Σ_g E_g/E_r − 1| = 1.1e-13 … 1.9e-12, of |Σ_g F_g − F_r|/|F_r|
= 2.1e-16 … 1.5e-15. The gas row's exchange is the sum of the group rows' exchange terms by construction (`Mg.xch`).

**Budget of each group row** (`mb/p2c/budget.jl`, step 14800 of `t_mb26`, zones 27–60, L☉; the script evaluates emission, absorption,
transfers, ΔL and dE/dt from the record and has no velocity-dependent terms, so the residual column is what advection and
compression work carry plus the record's rounding):

| group | emission | absorption | line cooling in | transfers | net source | ΔL across the shell | dE/dt | residual |
|---|---|---|---|---|---|---|---|---|
| 1 IR | 1030.8 | 692.5 | 633.1 | — | 971.4 | 971.2 | 2.1 | −1.9 |
| 2 optical | 7874.0 | 6199.7 | — | −3.8e-7 | 1674.3 | 1721.6 | −34.6 | −12.6 |
| 3 LW | 3.4e-12 | 2.24e-6 | — | +3.8e-7 | −1.86e-6 | −1.43e-6 | — | −4.3e-7 |
| 4 ionising | 415.14 | 415.12 | — | — | 0.021 | −2e-16 | — | 0.021 |
| Σ | 9319.9 | 7307.3 | 633.1 | 0 | 2645.7 | 2692.8 | | |

The LW group absorbs what flows in (1.44e-6 L☉ at zone 27) and hands 17 % of it to the group below as fluorescence; the ionising
group is in on-the-spot balance to 5e-5 (it emits and reabsorbs 415 L☉ in place and transports nothing).

**Total energy (EDIAG).** `EDIAG` evaluates the conservative total-energy row at every converged stage and reports what the rows the
solve actually used left over. Grey: 3741 L☉ (§12; bands: zones 1–26 −0.4, 27–50 +442, 51–87 +19, 88–100 +3280 — the last is u × the
radiation-momentum residual at the FLUXTIE interfaces and belongs to the energy-formulation work). Stage 1: 3754; 2a: 3801. The final
configuration at 8076ce0 gave **4315 L☉** (`t_mb26`, 490 steps, p10 4309, p90 4322), 574 more than grey, and the per-zone table
(`EDIAG=2`, `t_mb34` against grey `t_mg24`) put all of the difference in zones 36–57 (T = 900–1700 K, molecular infall):

| zone | 36 | 38 | 40 | 42 | 44 | 46 | 48 | 50 | 52 | 54 | 56 |
|---|---|---|---|---|---|---|---|---|---|---|---|
| grey imbalance [L☉] | 38.7 | 13.4 | 6.1 | 3.9 | 2.6 | 1.9 | 1.5 | 1.1 | — | — | — |
| multigroup, 8076ce0 | 49.0 | 33.2 | 34.0 | 41.7 | 54.7 | 65.2 | 57.2 | 22.0 | 9.0 | 7.3 | 4.5 |
| line cooling emitted into the IR group, `Mg.lcl` ΔV | 10.4 | 19.7 | 28.1 | 38.0 | 52.3 | 63.3 | 55.6 | 21.0 | 8.5 | 6.7 | 4.2 |

The difference is the H₂ line cooling, zone by zone (Σ over zones 27–56: 621.5 L☉). *Cause:* stage 2b emits the coupled zones' line
cooling into the IR group, but only where the gas row is the internal-energy row; a row that holds gas + radiation (the conservative
total row, the `lrad` row without `GASROW`, and therefore EDIAG's all-zones total row) still subtracted the whole chemistry cooling
`cpL`, as in grey where the line photons leave the system. Two consequences: the diagnostic counted the line emission, which the solve
had moved from the gas into E_1, as lost; and — a real inconsistency — in the zones the solve closes with the total row (zones 1–26
here) the line photons were removed from the gas and not given to any group. At the checkpoint the second is harmless (line cooling
of zones 1–27: < 0.1 L☉); in a prestellar core closed with total rows it would not be.

*Repair:* the group row gets the line emission in every coupled zone, and a gas row that holds gas + radiation takes the same term
back (`mg_rows!` in `MGRad.jl`; one added term after the chemistry cooling in the gas row of `TitanResidFast.jl`, MGROUPS only —
*merge note for energy-compat:* a source term, no change of the row's discretisation). With it (`t_mb38`, `EDIAG=2`, 100 steps):

| band | grey `t_mg24` | multigroup 8076ce0 `t_mb34` | multigroup, repaired `t_mb38` |
|---|---|---|---|
| zones 1–26 | −0.4 | +0.4 | +0.4 |
| zones 27–50 | +442 | +1016 | **+438** |
| zones 51–87 | +19 | +85 | **+19** |
| zones 88–100 | +3280 | +3214 | +3213 |
| all | 3741 | 4315 | **3670** (per-step median 3676, p10 3671, p90 3681, 90 steps) |

Over 500 steps with the committed code (`t_mb42`): median 3671 L☉, p10 3665, p90 3677 (490 steps; 40 steps `t_mb29`: 3677).
The multigroup rows now leave the same total-energy imbalance as the grey rows, band by band: the group rows add no energy error of
their own, and what remains is the grey stack's (§12), owned by the energy-formulation branch.
### 20.5 Cost

Measured, 8 threads, 100 zones, from the checkpoint (protostar with a photosphere; 31 Newton iterations per step in all stacks):

| | grey `t_mg13` | stage 1 `t_mg14`, `t_mg16` | 2b `t_mb06` | 2c 672c2fd `t_mb18` | final 8076ce0 `t_mb23` |
|---|---|---|---|---|---|
| wall time per step | 1.64–1.67 s | 2.45–2.55 s | 2.96 s | 10.75 s | **4.19 s (×2.5 grey)** |
| allocation per 100 steps | 275–278 GB | — | 430 GB | 1852 GB | 717 GB |
| garbage collection per 100 steps | 24–25 s | — | — | — | 70 s |
| Jacobian assembly (`matgen`) per Newton iteration | 42.6 ms | 53.3 ms | — | — | 113 ms (`t_mb27`, CPLPROF) |
| `update` per Newton iteration | — | 7.5 ms | — | — | 18.7 ms |
| banded LU (n = 1768, bandwidth 50) per 50 steps | 0.6 s (block solver) | 16–18 s | — | — | not timed separately |

In the final code 85 % of a step is the Jacobian assembly and 13 % the update (which re-evaluates the group records at the new
iterate). The assembly went from 42.6 ms (grey) to 53.3 ms with the wider dual numbers of stage 1 (102 partials instead of 54) and to
113 ms with the group physics of 2b/2c evaluated at the iterate — the no-lag requirement: in 500 steps of `t_mb26` 1.9e7 evaluations of
the group opacity ratios (3562 thread-seconds, 7.1 per step) and 6206 thread-seconds of correlated-k expansions. The untyped-grid defect
that made 672c2fd cost 10.75 s is repaired (§19.3).

In the prestellar collapse from the initial conditions the multigroup run costs the same per step as the grey one (1.84–1.99 s against
1.96 s, §20.6): the group-field rates and the opacity ratios run only in zones with a record of the star's light.

What the plan's remedies (§7, §11) would buy, from these measurements — none was built:

* *Analytic group-row Jacobian or two-pass colouring* (the material sweep keeps 54 partials, the group rows get their own narrow
  pass): removes the width cost. Stage 1 measured that cost on the material alone: 53.3 − 42.6 = 10.7 ms per iteration, 0.33 s per
  step. Of the 60 ms per iteration that 2b/2c added, the part that is dual arithmetic at width 102 would shrink by up to 102/54; if all
  of it scaled, 0.9 s per step more. Bound: 0.3–1.2 s of the 4.19 s. It does not bring the cost to the plan's ×1.2 target by itself.
* *What would:* the opacity ratios and their correlated-k expansions at the iterate are the largest single item (≈ 20 thread-seconds
  per step, 2.5 s of wall time if perfectly parallel; the two timers of the previous paragraph may overlap, and part of the
  expansions is the grey opacity's). They are evaluated once per colour per iteration in dual numbers; with the
  group rows in a second pass they would be needed once per iteration in plain numbers plus their T, ρ, x derivatives (three more
  columns). That is the same restructuring as the first item and is where its real gain lies, but the number is an expectation, not
  a measurement.
* *Pivoted block solver in place of banded LAPACK:* the LU is 0.33 s per step (8 %); a block-pentadiagonal elimination with 17 × 17
  blocks scales as (17/9)³ of the grey solver's 0.012 s per step, ≈ 0.08 s.
* *Jacobian-free Newton–Krylov with the banded matrix as a lagged preconditioner:* replaces most assemblies by residual evaluations.
  Not measured; it changes the convergence behaviour of an iteration that already fails 18 times per 100 steps for reasons outside the
  group rows (§20.1), so it should not be tried before that is resolved.
* *Allocation:* 7.2 GB per step against 2.8 GB grey, 0.45 s per step more garbage collection; typed, preallocated group work arrays
  for the update would remove most of it.

For correctness nothing more was needed: the 2.5× is affordable for the 100-zone production runs (z100mm: 1e4 steps in 4.6 h grey,
11.6 h multigroup).
### 20.6 From the initial conditions: the multigroup run does not reach the protostar

Set-up as `docs/POPIII_STACK.md`: abn02red initial conditions, 100 zones, production physics (env files of `z100mm`), `MGROUPS=4` from
step 1, 8 threads. A grey control was run from the same tree and the same files, because `z100mm` is not a clean reference (it was
restarted through several code versions).

| | grey control `t_mb32` | multigroup `t_mb25` (8076ce0) |
|---|---|---|
| log n_c ≥ 8 | step 94, t = 2.2774e5 yr | step 147, 2.2827e5 yr |
| ≥ 9 | step 184, 2.3983e5 yr | step 346, 2.4028e5 yr |
| ≥ 9.5 | step 190 | step 451, 2.4188e5 yr |
| ≥ 10 | step 214, 2.4201e5 yr, Δt = 2.2e9 s | step 900, 2.4264e5 yr, Δt = 4.4e7 s |
| ≥ 22 (protostar) | **step 273**, 2.42760e5 yr, T_c = 4.6e4 K | **not reached**: stopped at step 1000, log n_c = 10.16, Δt = 1.9e7 s |
| Newton failures up to step 100 / 200 / 300 / 400 / 500 | 21 / 46 / 53 / 57 / 57 | 24 / 52 / 83 / 116 / 151 (333 at step 1000) |
| wall time per step | 1.2–2.2 s | 1.84–1.99 s |

**The multigroup stack does not pass this test.** Up to log n_c ≈ 8.5 the two runs fail equally often; then the grey run's failures
stop and it collapses to the protostar in 90 more steps, while the multigroup run keeps failing 33–37 times per 100 steps with Δt
held 50 times smaller at the same central density, and creeps. The run was stopped at step 1000 (0.1 dex in 100 steps); all runs of
this section are stopped.

What the failures are, as far as measured:

* In both runs the failing iterations end with the same pattern in the base unknowns (print of the last corrections per equation):
  δr/r = 1e-5 … 7e-4 and δm/m = 3 δr/r at zones 6–8, δE_r/E_r = 1e-4 … 5e-3 at zone 2, δF_r at zones 2–4, changing sign from one
  failure to the next. These are the innermost zones of the fixed logarithmic grid (Δr = 2–7e9 cm, optical depth per zone 1e-13,
  F/(cE) = 1e-11 … 1e-10, cΔt/Δr = 1e8 … 5e8 at Δt = 3e7 s): a free-streaming, isotropic radiation field crossed 1e8 times per
  step. The mode exists in the grey stack; the grey run gets through it.
* In the early collapse of the multigroup run (`t_mb33`, `t_mb36`) the failing iterations end with the base measure converged and
  ln E_1 of zones 6–12 still moving by 1e-5 … 1e-4: most simply the logarithmic group variable being one iteration behind
  (§20.1, item 3), i.e. the same slow iterations seen through the group measure.
* *Two repairs of the linear solve were tried and are not in the code* (negative results; the hypothesis was that the banded LU
  loses the central zones' corrections to round-off, cΔt/Δr being 1e8–1e11). (a) Column equilibration in addition to the row
  scaling (tree `wip22`, run `t_mb37`): failures 27 / 55 / 84 at steps 100 / 200 / 300, log n_c ≥ 8.5 at step 243 — as without
  (24 / 52 / 83; step 227). (b) Column equilibration plus two steps of iterative refinement (tree `wip24`, run `t_mb39`): the
  first solve is accurate to 1e-8 … 1e-10 of the largest correction and the refined one to 1e-14, and the failures are 22 / 51 /
  83 at steps 100 / 200 / 300, and step 300 is at t = 2.3926e5 yr with log n_c = 8.89, the same time as step 300 of `t_mb25`.
  **The linear solve is not the obstruction.**
* *The iteration limit is not the obstruction either* (`t_mb41`, bce234e, `NITER=50` instead of 25): failures 26 / 54 / 85 / 118
  at steps 100 / 200 / 300 / 400 (`t_mb25`: 24 / 52 / 83 / 116), log n_c ≥ 8.5 at step 189, 8.81 at step 300. After 50 iterations
  the last corrections are the same as after 25 (δr/r = −4e-5 and δm/m = −1.2e-4 at zone 7, δE_r/E_r = −3.4e-4 and δF_r at zone 2):
  the iteration does not converge slowly, it stalls in an oscillation of the centre zones.

**What is not known:** why the multigroup run keeps failing after log n_c ≈ 8.5 where the grey run stops failing. The failing
unknowns are the base stack's in both. Candidates that the measurements above do not separate: (i) the group pair (ln E_1,
F_1) duplicates (E_r, F_r) in zones where nothing absorbs or emits, and the pair of rows changes the Newton path of the
oscillating centre mode — the grey iteration leaves the oscillation, the multigroup one does not; (ii) the group tie and boundary
rows at the centre. (ii) is the energy-formulation branch's area and was not touched. The next measurement would be the per-
iteration corrections of one failing step in both stacks from the same state (a grey checkpoint at log n_c ≈ 9 restarted grey and
multigroup). Until this is resolved **a multigroup run has to start from a grey checkpoint after protostar formation** — the
configuration validated in §20.1–20.4 — and the science question at the earliest epoch (does LW or ionising light get ahead of
the photosphere during protostar formation) is answered only from step 14400 on.

## 21. MGROUPS on the production code (branch `mgprod`: logmass b482bdc + mg2b 9248fbf)

Tom (22 Nov): production will always be multigroup from now on (non-LTE effects). `mgprod` brings the validated multigroup code (§10–§20) onto
`logmass`, the code zie1 and zie3 run (NKRYLOV with AD J·v and the band preconditioner, log-mass predictor, ENVEUL/ENVCONS, ETOTMON,
LOCALJ/NLOIT/SLIMP=2 …). Merge commit c9c0236 (mg2b merged into logmass; 135 commits on one side, 10 on the other); everything below is what had to
be adapted, not bypassed. Production settings plus `MGROUPS=4` and nothing else.

### 21.1 The port

* **Star light of the coupled zone** (the one real conflict: logmass replaced the lagged star-light inputs by the sweep `sl_sweep!`, every non-local
  quantity from the iterate; mg2b had its own q_g bookkeeping). The sweep gives T_src, w_q and T_c of the iterate exactly as in the grey path
  (mg2b kept the prepare pass's); with MGROUPS its callback `mgqt(k, T_c)` fills every group's q_g = c u_g/c u_g(start of step) (`sl_qt_mg`) and the grey
  q is that of group MGSLG. The H₂ Lyman–Werner closure (`mg_h2lw!`) is Dual-complete: the column from the photosphere is a prefix sum of values plus the Dual
  corrections of the zones in the band window of the consumer zone (`winv`, as the grey LW columns) — all zones in the 1-partial product — and T_c enters as a Dual.
* **Zone chemistry terms** `cpl_tqg(t, ρ, T, x₁, x₂, q_g, s, t, g, dp)`: `cpl_tq` with the group fields (static field + group fields through
  `ChemNet.photorates_mgq`), plus what logmass added: R_Lyα of the iterate (g), the deep weight (dp), the HM88 perturbers. The zone's local Jacobian has
  the variables (ρ, T, x₁, x₂, q₁…q_G, s, g, dp, t) (`cpl_zone_qg`, 8 outputs: the 8th is the line cooling alone, which the group rows take into the IR group).
* **Opacities** (NLOIT with the group record): grey (R_E, R_P, R_R) and the zone's group record from one `group_fast` call (the groups sum to the grey mean:
  `group_fast` takes logmass's H⁻ Kirchhoff, CIA at every node and ln-occupation ratios); the bound–free blend of the deep weight blends the records
  (`mg_rec_blend`). Slopes: the grey ratios keep logmass's exact Dual slopes in (ρ, T, x_H⁺, x_H₂); the record's slopes in those and in the star-light
  variables (q_g, s, t, g, dp) are central differences (relative 1e-5/1e-6 in T, ρ, x, 1e-2 in the star-light variables), because `group_fast`/`mg_pack` are Float64.
* **NKRYLOV with groups** (`NewtonKrylov.jl`): E_g (log) and F_g (linear, scaled by the nominal flux) are unknowns 10 … 9 + 2G of the GMRES (codes 8 and 9; weights as
  `Trbdf2.wnorm`: E_g/(E_g + E_floor + MGEFL E_r), F_g nominal/(max(|F_g|, F floor, MGEFL |F_r|))); `update!` applies them through `mg_update!`; the snapshot/restore
  of the trial updates also carries E_g, F_g, f_g, h_g, tie weights, g_g and the opacity records. **Band width:** the band Jacobian has 5 block diagonals of neqn × neqn;
  neqn goes 9 → 9 + 2G = 17 (G = 4), the LU bandwidth kl = ku = 3 neqn − 1 goes 26 → 50, n = neqn (N + 5) = 1785 against 945: the banded LU costs ∝ n kl (kl + ku), about 7× the grey one.
* **J·v by AD includes the groups' Eddington factors**: `mg_eddfac_dual!` runs `TitanCore.eddfac_dual` once per group on exactly the arrays `mg_eddfac!` gives the Float formal
  solution (χ_g, κ_E,g and the source from the zone record, Raman, H₂ fluorescence, E_g, F_g, I_cmb b_g), so f_g, h_g, the tie weights and g_g (and the grey f of the total rows,
  Σ f_g E_g/Σ E_g) carry derivatives; the grey `eddfac_dual` is not used then. The second filter of TR-BDF2's error estimate is the exact one (`refilter_mg!`, §20.1) followed by the Krylov solve.
* Small adaptations: the line cooling is subtracted from the gas row only where the row holds gas + radiation (`!(lrad && GASROW)`; logmass has no `etotal`);
  `nlost_restart!`, `ChemNet.photorates_t`, `tl3env` (static field + group fields), `starlight_setup` unchanged in substance.
* New diagnostics (default off): `NKCHECK=2 NKCHECKN=n NKROWPROBE=0` also compares the AD product with the central finite difference through `update!` (per row, per equation,
  and outside the front zones `NKZX=36:46`).

### 21.2 Gates

**(a) MGROUPS unset is bit-identical to logmass.** 30 steps from zie1's `m2c_z19zie1S8_auto1` (jstep 30300, copy of 22 Nov 19:16), run from a worktree of b482bdc and from the
merged tree, same 8 cores/threads: final `tstate` md5 09ce1d440694852b728938aebd08155f, `aux` md5 49955c55276492341e069dd39295910a in both; `tools/ckcompare.jl`: 568 of 568 quantities
identical, 11 Newton failure lines in each; repeated on the final tree (tstate/aux md5 the same, 568 of 568 identical). The MG changes touch the grey path only through `TitanCore.eddfac_dual`'s keyword `ximr`
(default `P.ximr`), `NewtonKrylov.nkcode` (a copy of `c.code`), the snapshot (empty without MGROUPS) and `check!`.

**(b) AD J·v against the finite difference** (`NKCHECK=2 NKCHECKN=n`, same state, iteration 2 of the first attempts; row scale Σ_j |J_b,ij w_j|; eps 1e-5 in the weighted norm; ε/10 and 10ε give the same
picture). All rows, production settings (CPLJLAG default 3e-3, 0.1):

| | rows | rows > 1e-4 | rows > 1e-2 | 2-norm rel | worst row of x_H⁺ |
|---|---|---|---|---|---|
| grey (5 checks) | 845 | 113 131 110 98 115 (12–16 %) | 74 71 63 53 50 (6–9 %) | 3.6e-5 – 5.9e-5 | 1.3e3 (zone 40–43) |
| MGROUPS=4 (3 checks) | 1645 | 262 253 227 (14–16 %) | 163 141 121 (7–10 %) | 4.3e-5 | 1.5e3 (zone 44) |

The rows that fail are the same in both: zones 38–44 (photosphere, H₂ front, ionisation front; the iterate there is not smooth: the finite difference moves the species by orders of magnitude;
x_H⁺ 1e3 × row scale, u 25–37, T 23–147, F_r 258 in grey). Outside the front zones (`NKZX=36:46`, CPLJLAG=0) the AD product is the finite difference to its own accuracy:

| worst row per equation, outside zones 36–46 | r | m | ρ | u | T | E_r | F_r | x_H⁺ | x_H₂ |
|---|---|---|---|---|---|---|---|---|---|
| grey | 1.0e-5 | 3.0e-5 | 2.1e-4 | 3.3e-5 | 1.0e-4 | 1.0e-4 | 0.61 (zone 85) | 1.2e-5 | 1.6e-5 |
| MGROUPS=4 | 1.0e-5 | 2.2e-5 | 2.2e-4 | 2.8e-5 | 7.2e-5 | 9.7e-6 | 3.5e-11 | 2.1e-5 | 7.3e-5 |

MGROUPS=4, groups: E_g1 5.7e-5, E_g2 6.1e-5, E_g3 1.5e-4, E_g4 7.2e-5, F_g1 7.3e-2 (zone 76), F_g4 1.9e-4; F_g2 and F_g3 4.6 and 11 at zone 101, the outermost interface, where
the group fluxes are 1e-5 … 1e-4 erg cm⁻² s⁻¹ and the row is a difference of terms of order 1 (the grey F_r row has 0.61 at zone 85 for the same reason); rows > 1e-4 outside the front: 57 of 746 (grey), 142 of 1458
(MGROUPS=4). The group rows in the front zones (E_g 0.5–130, F_g 2–330 of the row scale) are as bad as grey's u, T, E_r, F_r rows there.

**(c) Restart from a grey checkpoint with MGROUPS=4** (the §20 path). zie1 `S6_auto1` (jstep 23300, 100 zones): the first step fails 7 times (Δt 7.5e6 s, then ×¼ each: 1.9e6, 4.7e5, 1.2e5, 2.9e4, 7.3e3, 1.8e3)
and is accepted at 4.5e2 s (first snapshot Δt 5.4e2 s); the group fields relax in the next ~15 steps (L 6.78e6 → 6.64e6 L☉ over 5e5 s). The same restart on zie1 `S8_auto1` (NKCHECK runs): 3 of 3 attempts fail at 7e6, 1.75e6, 4.4e5 s.
zie3 `fp3a1` (298 zones): see 21.3.

### 21.3 Windows (production settings, 8 cores, Julia -t 8, a loaded box: load average 30; wall includes ~10 min of compilation in the first 100 steps)

**zie1, 300 steps from `S6_auto1`** (jstep 23300, t = 273441.8 yr, 100 zones, 193 M☉, L = 6.8e6 L☉; runs `gwin1` grey, `mwin1` MGROUPS=4; the zie1 snapshots every 5 steps).

| | grey (logmass) | MGROUPS=4 |
|---|---|---|
| Newton failures (`divergence` lines) | 62 (brief: 64) | 42 (7 of them at the restart step) |
| TR-BDF2 failures (fail_tr / fail_bdf) | +19 / +43 | +35 / +7 |
| Newton linear solves (J_b reused), matrix-vector products | 11788 (2054), 20748 | 5378 (2006), 13054 |
| Δt over snapshots, min – max (median) | 6.6e5 – 2.3e7 s (3.9e6) | 1.4e2 – 6.9e3 s (1.7e3) |
| limiter of the error estimate (DTERR trace lines) | x_H⁺ 14, x_H₂ 1 | ln E_4 12, ln E_3 1, ln E_2 1, x_H₂ 1 (zones 44–50) |
| simulated time, 300 steps | 34.48 yr = 1.088e9 s | 1.55e-2 yr = 4.9e5 s |
| wall, steps 23400–23600 | 1116 s = 5.6 s/step | 2138 s = 10.7 s/step (12.4, then 9.0) |
| wall per simulated yr (those steps; grey 25.5 yr, MG 1.06e-2 yr) | 44 s | 2.0e5 s (4600 ×) |

Physics at the restart state (grey t = 273441.8 yr; MGROUPS after 4.9e5 s; the grey run's first snapshot is 10 yr later):
T_c 1.4314e8 K in both; M* 193.347 (MG) against 193.350 M☉; R* 77.43 R☉ in both; L(r_ph) 6.640e6 against 6.799e6 L☉ (−2.3 %; MG median over the window 6.862e6 against 6.800e6, +0.9 %; the MG luminosity falls
from 6.78e6 to 6.64e6 L☉ during the group relaxation of the first 100 steps); T_eff(L) 8154 against 8202 K; r_ph 1291.5 R☉ (the grid's interface radius) in both; r(x_H⁺ = 0.5) 2008 against 1983 R☉ (+1.3 %).
The grey and the MG window cannot be compared at a matched later time: MG covers 0.0155 yr. A run with MGROUPS to the grey run's 34 yr is 1.3e10 s of wall at this Δt.

**zie3, 40 steps from `fp3a1`** (jstep 5740, t = 236223.5 yr, 298 zones, L = 3.3e3 L☉, r_ph = 109 R☉, T_eff 4200 K, T_c 1.16e5 K; the old zie3 state of the `roots` work; runs `gz3`, `mz3b`).
Grey: 7 Newton failures in 40 steps (all at zones 111–112: x_H⁺, T, E_r, F_r at zone 248–249; the cycles of `roots`), 1363 linear solves, Δt 4.9e3 – 3.1e4 s, 4.9e5 s (0.0156 yr) simulated, 5.5 s/step.
MGROUPS=4: **does not run.** The first step at Δt = 1.6e4 s fails (the band correction has |δ|_W = 7e92, Krylov step λ = 1e-18), the second attempt is the zero pivot of §20.1 (`LAPACKException(5134)`), the third converges
at 407 s but its BDF stage (Δt/2) does not; the step is accepted only at Δt ≈ 2e-6 s, the next ones at 1e-9 … 1e-8 s (21 failures in 6 steps; stopped by hand at jstep 5746, 1e-7 s simulated).
It fails in the outer cloud (zones 210–221, F_g1/T/E_r rows; the smallest band pivots are F_g4 of zones 267–273), not at the front zone 111: §21.4 item 1. The first zie3 attempt, before the empty-group mask of NKRYLOV, failed all 60 attempts.
The dt-continuation of `roots` (dense AD Jacobian, `Roots*.jl`, 800 lines of tooling for neqn 9) was not ported: with neqn 17 and the group rows it is not a cheap cherry-pick, and the MG zie3 start does not reach the front.

### 21.4 Open items found in this round

1. **A group that is empty at a restart breaks the band solve on a long grid (zie3, 298 zones to 1.4e6 R☉).** `MGPIV=1` (`JuliaSolver.matslv!`, diagnostic, default off) prints the smallest pivots of the row-equilibrated band matrix:
   1e-186 at F_g4 (the ionising group's flux) of zones 267–273 (median pivot 0.3); in the first iteration the correction of the band solution is 1e92 (T of zone 213) … 1e132 (F_g1 of zone 216, weight 0.3), the Krylov step is cut to λ = 1e-18…1e-98
   and the iteration fails; attempt 2 is the known zero pivot of §20.1 (`LAPACKException(5134)`, last ghost block). The columns of an empty group's flux are 1e-186 of their row: the unknown is not determined by any equation
   (E_g4 ~ 1e-150 E_r, F_g4 nominal 1e-150). On zie1 (100 zones, `S6_auto1`) the same restart passes after 7 cut attempts. NKRYLOV now leaves an entry out of the Krylov system when its weight is below 1e-60 (`GWMIN`: E_g or the
   nominal F_g below 1e-63 E_r, F_r; `GMASK`: they get no correction); that removed the 60 failures of the first zie3 attempt (the 1e-60 floor of the weights had made the band step of these entries the whole norm) but not the
   conditioning of the band matrix itself. A cure belongs in the group unknowns (a linear, floor-scaled variable for a group below its floor instead of ln E_g) or in the restart partition; neither is in this round.
2. **The step size under MGROUPS=4 on the zie1 window is set by ln E_4 in the ionised region** (zones 44–46, E_4/E_r 5e-4 … 1e-4, the Lyman-continuum photons absorbed by a neutral fraction of 1e-4 … 1e-6, τ_ion ~ 1 per zone): the error estimate
   is 2–3 times the tolerance in ln E_4 for Δt above ~1e3 s while the grey run takes 4e6 s (limiter x_H⁺). x_H⁺ is the unknown, 1 − x_H⁺ = 1e-6 is a cancellation: an error of 1e-8 in x_H⁺ is 1 % of the neutral fraction and several per cent of ln E_4.
   A neutral-fraction unknown (ln x_H) would remove it; not done.
3. The record's slopes in the star-light variables and in (T, x, ρ) are central differences (`mg_rec_slopes`, `mg_sl_slopes`): the AD product is exact for the grey ratios only. Making `group_fast` and `mg_pack` generic in the number type removes the
   26 extra record evaluations per zone and Jacobian refresh (the NLOIT sweep is the largest part of the MGROUPS cost).
4. `MGCLAMP` (±3 in ln E_g per iteration, `mg_dmax!`), `MGEMIN`, `MGBFLOOR`, `MGCUFL` and the new `GWMIN` are clamps/floors in the sense of the design rules; they are the numerical parameters of §19.2, now with the Krylov mask added.

### 21.5 Grey star-light closures that MGROUPS makes removable (listed, not deleted)

With MGROUPS as the production path the group fields are the star light of every coupled zone (§18, §19.4); these grey closures then have no function. Deleting them changes the grey
stack and belongs with the decision to switch production.

| what | where | status with MGROUPS |
|---|---|---|
| bolometric dilution W of the star light: `STARLIGHT`, `SL3` rates `starlight_setup.rates` (W branch), `SLWFLUX`, `SLWFLUX` in `sl_sweep!` | `PopIIIMaterial.jl` | unused (the groups' c u_g); the colour temperature rule (`SLBLEND`, `SLEB`: T_src, w_q, T_c) stays: it is the in-group shape and the sweep's T_c |
| Lyman–Werner shielding by columns: `SLSHIELD`, `fsh_h2`, `fsh_hi`, the LW part of `sl_sweep!` (`lwcols`, `sl_lwon`, prefix sums P1, P2, `S.fs`), `lwheat!` | `PopIIIMaterial.jl` | unused: `mg_h2lw!` (photon-conserving closure, Dual-complete) replaces it |
| the grey zone terms: `cpl_tq`, `cpl_zone_q`, `cpl_vjq`, the 9-variable `cpl_liftq`, `cpl_closeq`, `TX.CPL_ZONEQ` (the zones without a star-light record still use them) | `PopIIIMaterial.jl`, `TitanResidFast.jl` | `cpl_tqg`, `cpl_zone_qg` replace them in star-lit zones |
| `LOCALJ`, `LOCALJTAB`, `ljon`, `tl3env`'s `ljW`/`ljs` branch, `_phq_combine`, `ChemNet.photorates_lj`/`photorates_lj_a0` (the J = J_static + W B(T_c) of one dilution for all bands) | `PopIIIMaterial.jl`, `ChemNet.jl` | unused (`photorates_mgq`: static field + group fields; `lj_stim`, `lj_tables` stay for the Milne factor) |
| the grey q, t, g, dp slopes of the NLOIT ratio (`sq`, `st`, `sg`, `sdp` branch of `nlo_it`) | `PopIIIMaterial.jl` | the group-field branch (`mg_sl_slopes`) replaces it where a zone has a record |
| `NLOPC` restart test in `nlost_restart!` | `PopIIIMaterial.jl` | defect (§18.4): the `MGON` branch is the fix; drop the test |
| `CONV=1e-3` of `run.env` (not read by `popiii_m2c.jl`, §19.4), `SLIMPDBG` | env files, `TitanResidFast.jl`, `PopIIIMaterial.jl` | dead / debugging |

### 21.6 The Krylov operator is the exact derivative (mgjac; §21.2 b, §21.4 item 3 and the outermost interface)

Task: J·v of the Newton–Krylov solve (`NewtonKrylov.adjv!`, forward mode, one partial) must be the exact derivative at the iterate; reuse of local Jacobians (CPLJLAG) belongs to the
band preconditioner only; no derivative left out. Result at the three restart states of §21.2/§21.3 and two states inside the zie1 window, grey and MGROUPS=4: **every row of the grey equations agrees with the finite difference to ≤ 1.3e-5 (median 3e-11, 2-norm 1.4e-10 – 1.6e-10) except F_r rows of the outermost interface (zone 101, 2.4e-3 – 3.9e-3; one row of 1.4e-4 at S6_auto1), and the same for MGROUPS=4 (2-norm 1.7e-10 – 1.8e-10) except the group fluxes F_g of zone 101 and the F_g4 rows at the ionisation front (zones 40–41, 2.6e-3, open, below)**.
The 1e3 of §21.2 (b) was not a missing derivative of the code; three things were in it, two of them in the check:

1. **The finite difference left its linear range** (x_H⁺ rows, zones 38–44). The species are x e^δ and the neutral fraction n_H/n_H,tot = 1 − x_H⁺ − 2x_H₂ of the ionised zones is 1e-6 … 1e-9: a relative step 1e-5 of x_H⁺ changes it by a factor ~10 or more
   (and max(·, 0) clips it). `NKROWPROBE=2` (new: AD against FD column by column) at zone 40, CPLJLAG=0: diagonal element ∂R_{x_H⁺}/∂x_H⁺ AD 1.795e31, FD(ε) 2.292e34, FD(ε/10) 2.139e34; zone 43: AD 1.762e29, FD(ε) 2.260e32, FD(ε/10) 4.874e29: the
   difference converges to the AD value as the step shrinks (it cannot be taken further: round-off). Every other column of those rows (T, E_r, u, m, ρ, r, neighbours) agreed to ≤ 3e-6 of the row scale (≤ 1e-9 apart from the x_H⁺ columns). The check now limits
   the species steps to NKXS = 1e-2 of the neutral fraction (`NKCHECK=2`; NKXS=0 restores the old check), which is the only step the derivative of such a row can be tested on.
2. **The check evaluated J·v at a lagged state.** The finite differences leave the Float data the residual reads from the last `update!` (opacities, star-light state) at x − εv, and the AD product that followed saw those. In the solver the products are taken at the iterate
   right after its `update!`, so the Krylov operator was not affected, but the check was: T and E_r rows of zones 41–46 showed 1.6e-2 (grey) and 8.4e-3 (MGROUPS=4) of the row scale, independent of ε from 1e-9 to 1e-4 and of the window: with a zero-perturbation `update!`
   before every AD product (`check!`'s `adj!`) the same rows agree to 8e-6 (grey) and 1e-6 (MGROUPS=4); for the T row of zone 41 AD 1.52744e43 before, 1.50384e43 after, FD 1.50384e43. Repeated products are identical (`AD repeat` line).
3. **What was inexact in the product itself** (all removed; each is a derivative that was taken by finite difference, reused, or left out):
   * `cpl_close`, `cpl_closeq`, `cpl_closeqg` (CPLJLAG): under `TX.AD_JV` a zone's local Jacobian is reused only at exactly the same point; the band Jacobian keeps CPLJLAG (the preconditioner). With the default CPLJLAG=3e-3,0.1 the product was the derivative at the point of the last refresh of each zone.
   * the T_c (colour temperature) column of the local Jacobian was a central difference (`cpl_vjq`, `cpl_vjqg`: ln t, ε = 1e-3, "a Float in the photo-rate tables"). T_c is now a Dual all the way: `cpl_tq`, `cpl_tqg`, `mg_env`, `ChemNet.photorates_g`, `lj_stim`,
     `photorates_lj_a0` (the Float64 casts), the quadrature nodes of the direct photo-rates (`ChemNet._xgrid`: a Dual end point), `balmer_mean`, `mg_wg`, `mg_lwshape`. The tables are interpolated in ln T_c, so this is the exact derivative of the interpolant.
   * the opacity slopes in the star-light variables (grey q, t, g, deep weight: relative steps 1e-2, 1e-3, 1e-4 absolute; MGROUPS: `mg_sl_slopes`) and the record's slopes in (T, x_H⁺, x_H₂, ρ) (`mg_rec_slopes`, 1e-5 … 1e-6) are exact Duals now
     (**§21.4 item 3**): `G2Opacity.group_fast`/`_group_fast`/`_lwsums` and `MGOpac.mg_pack`/`mg_lines` are generic in the number type (the value part of the Dual evaluation is bit-identical to the Float64 evaluation on four states), `nlo_slopes` returns the record's slopes
     next to those of the ratios, `nlo_slq` (new) gives all star-light slopes in one Dual pass with 4 (grey) or G + 4 (MGROUPS) partials; `mg_rec_slopes`, `mg_sl_slopes`, `mg_slope` are deleted. The 26 extra record evaluations per zone and refresh are gone.
     The star-light slopes are reused when the key (iterate and star-light state) is identical (before: recomputed at every product).
   * `hbf_blend`, `mg_rec_blend`: a Dual deep weight at 0 or 1 takes the blend, so that its derivative is the one-sided one (the central difference of the old slope straddled the end).
   * `MGRad.mg_esurf` (the outer boundary of the group fluxes): the factor f_x of the surface energy was taken from the *value* of (f E − E_b/3)/(E − E_b), i.e. its derivative with respect to f_g (the formal solution, global) and E_g was left out: a dropped term of the F_g rows of zone 101.
     It is now a Dual (the clamp's active branch carries it).
   Numerical hazards of the Dual evaluation that had to be removed (each gave NaN or 0 partials with correct values): B_ν and 1/expm1 in the Wien tail (the derivative divides by expm1², overflow for x > 355): `G2Opacity._Bf`, `_bnuw`, `PopIIIMaterial._bnu`/`_div_expm1`; ForwardDiff's quotient
   divides by b² (underflow for the Planck weights of a cold gas, 1e-190): `G2Opacity._qd` (a/b with derivative (a′ − (a/b) b′)/b) in the group sums and the grey means. The values of the Float64 evaluation are unchanged except for rounding of the Wien-tail Planck function of `group_fast` (e^{-u}/(1 − e^{-u}) instead of 1/expm1(u)).

**Unit test of the Dual `group_fast`** (`scratchpad/gf_dual_test.jl`, four states, with and without the H(1s) Rayleigh/Raman sub-grid): derivative of all 52 outputs along a random direction in (ρ, T, T_w, n₁, n₂, n_H₂, n_He, n_H⁺, n_e, n_H⁻) against a Richardson-extrapolated central difference: ≤ 7e-10 relative where the output is not a cancellation; the n ≥ 2 bound–free group
sums k2_g (a difference of three sums, value 1e-5 of each) agree to 8e-5 (neutral gas) … 14 % (photosphere; the difference quotient itself is round-off there: it is 0.0 for some directions).

**Gate (`NKCHECK=2 NKCHECKN=1`, iteration 2 of the first attempt, eps 1e-5, species steps ≤ 1e-2 of the neutral fraction; worst row per equation over all zones)**

| state | rows > 1e-4 | median | 2-norm | r, m, ρ, u | T | E_r | x_H⁺ | x_H₂ | F_r (zone) |
|---|---|---|---|---|---|---|---|---|---|
| grey S8_auto1 (30300) | 13 | 3e-11 | 1.6e-10 | ≤ 8e-7 | 8.1e-6 | 5.6e-7 | 1.0e-5 | 2.3e-7 | 2.4e-3 (101) |
| grey S6_auto1 (23300) | 1 | 3e-11 | 1.4e-10 | see log | 1.1e-6 | – | – | – | 1.4e-4 (82) |
| grey window 23500 / 23600 | 13 / 8 | 3e-11 | 1.6e-10 | ≤ 8e-7 | 1.3e-6 / 1.2e-6 | 6.6e-7 / 4.8e-7 | 1.2e-5 / 5.3e-6 | 2.3e-7 | 2.6e-3 / 3.9e-3 (101) |

MGROUPS=4 (S8_auto1; S6_auto1; window 23500; window 23600): 2-norm 1.7e-10, 1.7e-10, 1.8e-10, 1.7e-10; median 3e-11; r, m, ρ, u ≤ 2e-7 (6e-8 at ρ); T 1.1e-6, 2.0e-6, 3.0e-8, 3.3e-8; E_r ≤ 9e-11 (the grey E_r row is E_r − ΣE_g); x_H⁺ 9.0e-6, 3.2e-6, 4.0e-9, 3.2e-9;
x_H₂ ≤ 3.6e-7; E_g1…E_g4 ≤ 1.1e-6 (all states); F_g1 1.5e-2 – 2.1e-2, F_g2 0.09 – 3.8, F_g3 2e-4 – 8.2, all zone 101 (F_g3: zone 70 in one state), F_g4 2.6e-3 – 2.7e-3 (zones 40/41, S8 and S6; 4e-5 inside the window).
(The three states of the window are S6_auto1 (23300), `gwin1_auto1` (23500) and `gwin1_auto0` (23600); the final checkpoint of the window is the same state as `_auto0`.) The earlier "rows > 1e-4: 262" of §21.2 (b) are 1 – 17 now.

**The exceptions, outermost interface (the row of the flux at the outer boundary, F_r and F_g, zone 101; §21.4 / §21.2 b: F_g2, F_g3 4.6 and 11, grey F_r 0.61):** these rows are differences of terms ~1e10 times the row scale (c E_surf …), and the finite difference quantises on the
ulp of those terms. Evidence: (i) forward and backward one-sided differences differ by a factor 2 – 8 (F_g2: AD −0.379, forward −0.867, backward −6.84, central −3.85); (ii) the same value −0.2337 for the response of F_g2 to ρ and T of zones 35:46 (windows), where AD says 1e-6: a
quantum, not a derivative; (iii) the error is not monotonic in ε (F_r zone 101: 3.9e-2, 8.6e-3, 3.9e-3, 3.3e-4, 1.3e-4 for ε/100 … 100ε); (iv) the column probe at the boundary (`NKROW=11,101;13,101 NKPZ=95:101`): the one column that carries the row, E_g1 of zone 100, AD −865.668,
FD(ε/10) −865.650 (2e-5), FD(ε) −847.2; F_g2: column r of zone 101 AD 0.3507, FD(ε/10) 0.363, all other columns AD < 1e-8 against FD(ε) noise 0.1 – 0.3. F_g1 zone 101 is the same noise reproducing from state to state (−863.4 at two states) because the states are nearly identical.

**Open (a real difference, not round-off): F_g4 at zones 40–41 (2.6e-3, S8 and S6)**, `NKROW=17,40 NKPZ=36:44`: column x_H⁺ zone 41 AD 9.960e29, FD 9.903e29 (0.57 %, FD(ε) = FD(ε/10)); AD has non-zero columns E_r zones 38, 41 and E_g2 zone 41 (−3.4e27 … +5.6e26) where the
finite difference is exactly 0. The Float residual does not depend on δE_r there (E_r is rebuilt from the groups), the AD residual does (the star-light sweep and the group closures read `ern` of the Dual state): the unknown E_r of the MGROUPS Krylov system is redundant (row E_r − ΣE_g) and its column of the group rows is not
the one `update!` implies. Not fixed in this round (it sits in `MGRad` rows / `mg_update!`, where the branch mgeg works); the size is 2.6e-3 of one row of one group.

**Windows (production settings, cores 16–23, loaded box; the baselines are the runs of §21.3, `winstats.py` on both)**

| zie1, 300 steps from S6_auto1 | grey before (mgprod 4582e2a) | grey now | MGROUPS=4 before | MGROUPS=4 now |
|---|---|---|---|---|
| Newton failures (`divergence`) | 62 | 62 | 42 | 43 |
| TR-BDF2 failures fail_tr / fail_bdf (increments) | +12 / +31 | +15 / +27 | +21 / 0 | +24 / 0 |
| linear solves (J_b reused), matrix-vector products | 11788 (2054), 20748 | 12247 (2079), 21726 | 5378 (2006), 13054 | 5285 (1986), 12913 |
| Δt (DTERR lines every 20 steps), min – median – max | 8.5e5 – 1.6e6 – 2.6e7 s | 7.6e5 – 3.3e6 – 1.4e7 s | 6.0e2 – 1.2e3 – 2.3e3 s | 6.0e2 – 1.3e3 – 2.8e3 s |
| simulated time in 300 steps | 25.9 yr | 31.7 yr | 0.011 yr | 0.010 yr |
| wall, steps 23400 – 23600 | 1116 s | 725 s | 2138 s | 556 s |
(The wall times are those of a box at load average 30; the code of the Krylov part, 844 s against 523 s of the grey run, is within that noise. The MGROUPS run's first 10 minutes are compilation in both.) Grey: no change in failures, the same step-size regime: the exact product does not change
what the Newton does at these states, it only no longer depends on lagged data. MGROUPS=4: the step size is still set by ln E_4 in the ionised region (§21.4 item 2), unchanged.
**zie3, 40 steps from fp3a1, MGROUPS=4: still does not run** (60 attempts at the first step fail): the Krylov start vector has a non-finite entry (band correction 1e92, §21.4 item 1; the star-light state of zone 92 inherits the NaN) — the empty-group conditioning of branch mgeg, not the product.

**Touched functions** (so that the merge with mgeg is easy): `NewtonKrylov.check!` (new diagnostics; `adjv!`, `gmres`, `krylov!` untouched), `PopIIIMaterial`: `cpl_close`, `cpl_closeq`, `cpl_vjq`, `_cpl_g`, `cpl_tq`, `nlo_ratio` (Dual branch), `nlo_slopes`, `nlo_slq` (new), `nlo_it`, `hbf_blend`, `mg_rec_blend`, `hbf_pure` (new), `_bnu`, `_div_expm1` (new), `balmer_mean`; deleted `mg_rec_slopes`, `mg_sl_slopes`;
`MGOpac`: `cpl_closeqg`, `cpl_vjqg`, `cpl_tqg`, `mg_env`, `mg_wg`, `mg_lwshape`, `mg_pack`, `mg_lines`, deleted `mg_slope`; `G2Opacity`: `group_fast`, `_group_fast`, `_lwsums`, `_Bf`, `_bnuw`, `_qd`, `_means_fast`; `ChemNet`: `photorates_g`, `lj_stim`, `photorates_lj_a0`, `_photorates_fast`, `_photorate_fast`, `_xgrid`;
`MGRad`: `mg_esurf` only (one line). New diagnostics: `NKXS`, `NKROWPROBE=2` with `NKROW`, `NKPZ`, `NKPW`, `NKPROWS`, one-sided differences, ε scan to 100 ε and ε/1e4, the repeat test.

### 21.7 The hydrogen ionisation unknown is the logit z = ln(x_H⁺/x_HI) (branch `mgxh`, from mgprod 08bb63b; §21.4 item 2, §21.6 item 1)

Problem: unknown 8 was ln x_H⁺ (x ← x e^δ). In the ionised gas 1 − x_H⁺ = 1e-6 … 1e-9, so a Newton or error-estimate correction of 1e-8 in x_H⁺ is 1 % of the neutral fraction; the convergence measure, the DTERR norm and the finite-difference
check were all blind to the neutral fraction (a relative step of 1e-5 in x_H⁺ changed it by a factor 10), and x_HI = 1 − x_H⁺ − 2x_H₂ was formed from a rounded x_H⁺.

**Change** (the discrete solution is the same; unknowns, weights and the bookkeeping of the state only):

* The state carries the neutral hydrogen as a third array, `TX.XSN[3]`/`XSO[3]` = x_HI = 1 − x_H⁺ − 2x_H₂ (also `SAVEX[3]`, the conserved combination `:x3`, the Krylov snapshot). x_H⁺ + x_HI + 2x_H₂ = 1 to the rounding of the sum;
  x_HI is never recomputed from x_H⁺ in a solve. `TX.hperturb(x₁, x₂, xn, δ, δ₉)` applies the corrections: x_H₂ ← x_H₂ e^{δ₉}, x_H⁺ = x₁ (c′/c)(x₁ + xn)/(x₁ + xn e^{−δ}), x_HI = xn (c′/c)(x₁ + xn)/(x₁ + xn e^{−δ}) e^{−δ}
  (c = 1 − 2x_H₂ before, c′ after): x_H⁺ = c′σ(z), x_HI = c′σ(−z), z → z + δ. It is the identity (bitwise) at δ = δ₉ = 0, generic in Duals (the residual's `xs1, xs2, xsn` are built with it; the band Jacobian and J·v differentiate through it), and
  x_H⁺ → 1 and x_H⁺ → 0 both keep their relative precision. `cpl_local!` (the initial guess of a step) solves in (z, ln x_H₂) (`TX.hlogit`).
* Everything that formed x_HI as 1 − x₁ − 2x₂ takes the direct value: `ChemNet.ck_eval/ck_expand/dxdt_k!/fullvec!/full_fast/eos` got the keyword `xn` (H = xn − the fast species' H nuclei; `starlight_terms`' H(1s) photoionisation sees it too), the zone terms
  `cpl_zone/cpl_zone_q/cpl_zone_qg` (new last argument; the cache key and the AD-exact reuse of the local Jacobian include it), `cpl_g`, `cpl_tq/cpl_tqg` (HM88 perturbers, R_Lyα via `lya_escape`), `nlo_comp/nlo_slopes/nlo_slq/nlo_it` (key of the slope reuse: also ln x_HI).
  `xneut(x₁, x₂, xn)` = (1 − x₁ − 2x₂) with its value replaced by xn: values accurate, derivatives (−1, −2) exact. `cpl_prepare!` takes xn from the last `cpl_finish!` while m.x still holds that x_H⁺, x_H₂ (`XNKEEP`; the free vector cannot carry 1e-9 to better than 1e-7),
  else 1 − 2x_H₂ − x_H⁺ with a floor 1e-40 (the existing species floor: z of a zone at x_H⁺ = 1 stays finite).
* **Error norms.** DTERR (`Trbdf2.wnorm`) and the Krylov weights: z_H enters as δz·m/(m + xfloor), m = min(x_H⁺, x_HI) of the new state, xfloor the existing 1e-6 (x_H₂ unchanged: δ ln x_H₂·x_H₂/(x_H₂ + xfloor)). δz is the relative error of whichever species is the trace one
  (the neutral fraction in the ionised gas, x_H⁺ in the neutral gas). Before, x_H⁺ ≈ 1 carried weight 1 on δ ln x_H⁺ ≈ δx_H⁺, i.e. an absolute 3e-2 on a neutral fraction of 1e-6: the ionised gas's neutral fraction was not controlled at all. `cpl_dmax!` (Newton convergence)
  uses the same m (max of the iterate's and the old). No new floor or clamp. The variable is named `z_H` in traces (was `x_H+`).
* The NKCHECK species cap NKXS (§21.6 item 1) is deleted: the check takes the default step.
* H₂: checked, not changed. x_H₂ is ≪ 0.5 in the zones that matter here (zone 50, the step-limiting zone: x_H₂ = 3e-7, x_H⁺ = 0.05; not scanned zone by zone), so c = 1 − 2x_H₂ has no cancellation; a gas with x_H₂ → 0.5 (the dense core of the collapse stage) would need the three-species softmax
  (x_HI, x_H⁺, 2x_H₂) instead of the logit: not needed for the star.

**Touched functions.** `ChemNet`: `full_fast`, `fullvec!`, `eos`, `dxdt_k!`, `ck_expand!`, `ck_expand`, `ck_eval`, `_ck_eval_barrier`. `TitanResidFast`: `XSN/XSO` (3 arrays), `cpl_alloc!`, `cpl_local_all!`, `cpl_newstep!`, `cpl_reset!`, `cpl_update!`, `cpl_dmax!`, `hperturb`, `hlogit`, `xmin1` (new), the species block of `residual!` (`W.xsn`, `CPLW`, the three `CPL_ZONE*` calls).
`PopIIIMaterial`: `material_gas0`, `starlight_terms`, `nlo_comp/_nlo_comp`, `nlo_slopes`, `nlo_slq`, `nlo_it`, `NloC`, `lya_escape`, `xneut` (new), `cpl_tq`, `_cpl_g/cpl_g`, `cpl_vj`, `cpl_vjq`, `cpl_zone`, `cpl_zone_q`, `cpl_closex` (new), `cpl_prepare!`, `cpl_finish!`, `cpl_local!`; `MGOpac`: `cpl_tqg`, `cpl_vjqg`, `cpl_zone_qg`.
`Trbdf2`: `SAVEX`, `save!/restore!`, `combos`, `old_from!`, `wnorm`, `refilter!`, `refilter_mg!` call, `finite_new`, `VNAMES`; `NewtonKrylov`: `extras`, `Snap`, `weights`, `trial_ok`, `badstate`, `check!` (NKXS removed); `popiii_m2c`: the three zone callbacks; `StageCons`: loops over the species copies. Not touched: `MGRad.jl`, the Newton–Krylov convergence code.

**Gates** (cores 24–31, runs `t_mgxh`):

(1) MGROUPS off is not bit-identical to mgprod (meant to change grey: the unknown, the weights and the rounding of x_H⁺ differ); the grey windows are below.

(2) NKCHECK=2, default finite-difference step (no NKXS), iteration 2 of the first attempt from `S6_auto1`, row scale Σ_j|J_b,ij w_j|:

| | rows > 1e-4 | median | 2-norm | z_H worst row | x_H₂ | T | E_r | F_r |
|---|---|---|---|---|---|---|---|---|
| grey, mgprod (NKXS cap 1e-2) | 1 (S6), 13 (S8) | 3e-11 | 1.4e-10 | 1.0e-5 (S8) | 2.3e-7 | 1.1e-6 | – | 1.4e-4 (zone 82) |
| grey, mgxh (no cap) | 3 | 3.0e-11 | 1.5e-10 | **1.5e-10** (zone 37) | 1.3e-9 | 1.2e-8 | 2.8e-9 | 7.8e-4 (zone 101, the outermost interface of §21.6) |
| MGROUPS=4, mgxh | 70 | 3.5e-11 | 1.8e-10 | **7.1e-10** (zone 37) | 2.3e-9 | 1.5e-8 | 1.3e-10 | F_g1 2.1e-2, F_g2 1.4e-2, F_g3 7.9 (all zone 101, noise of §21.6), F_g4 6.3e-4 (zone 40; 2.6e-3 before) |

Without the cap the x_H⁺ rows were 1e3 off in mgprod (§21.6): with z as the unknown the same rows agree to 1e-9 – 1e-10, (the F_r/F_g rows at zone 101 are the quantisation noise of §21.6; the ε/10 and 10ε runs show the same rows, F_r z101 3.8e-3 and 4.4e-4).

(3) Windows from `S6_auto1`, 300 steps, production settings (`winstats.py`; baseline: mgprod 08bb63b windows of §21.6, 'now'):

| | grey mgprod | grey mgxh | MGROUPS=4 mgprod | MGROUPS=4 mgxh |
|---|---|---|---|---|
| Newton failures (`divergence`) | 62 | 65 | 43 | **32** |
| fail_tr / fail_bdf increments | +15 / +27 | +13 / +33 | +24 / 0 | +16 / 0 |
| linear solves (J_b reused), matvecs | 12247 (2079), 21726 | 11905 (2125), 21811 | 5285 (1986), 12913 | 5142 (2187), 12600 |
| Δt min – median – max (DTERR lines) | 7.6e5 – 3.3e6 – 1.4e7 s | 4.3e5 – 3.0e6 – 2.1e7 s | 6.0e2 – 1.3e3 – 2.8e3 s | 5.7e2 – 1.2e3 – 2.8e3 s |
| limiter (DTERR trace, 15 lines) | x_H⁺ 14 | z_H 13 (zones 47–51) | ln E_4 12, … (zones 44–50) | z_H 11 (zones 45–46), x_H₂ 1, group fields 3 |
| simulated time | 25.9 yr | 25.4 yr | 4.9e5 s | 3.5e5 s (0.011 yr) |

Result: the unknown is now well-conditioned and the check is clean at the default step, the failure count drops under MGROUPS (43 → 32), but **the MGROUPS step size does not relax**: the limiter changes name (ln E_4 → z_H of the same zones 45–46) at the same Δt of 1e3 s. The estimate there scales as Δt^1.1 (4.1 at 2.6e3 s, 1.1 at 5.7e2 s), the
first-order scaling of the backward-Euler chemistry (CPL_THETA = 1, §21 production) — it is the time-discretisation error of the neutral fraction in the front zones, which ln E_4 already measured, not round-off of 1 − x_H⁺. The cancellation hypothesis of §21.4 item 2 is refuted as the cause of the small Δt; it was the cause of the Newton/derivative trouble (the NKXS cap, §21.6) and is cured.
Grey is unchanged within noise (the limiter is the same zones; 25.4 against 25.9 yr).

zie3, `fp3a1`, MGROUPS=4 (run `mz3x`): still does not run (first step: 60 failed attempts, stopped by the driver). The unknown change does not touch §21.4 item 1 (the band conditioning of empty groups in the outer cloud), which is where that start fails.

Runs: `/zpool/nvme/data/tabel_scratch/titan_popiii/runs/t_mgxh` (`chk_g1`, `chk_m1` NKCHECK; `gwin2`, `mwin2` windows; `mz3x`); the first window attempt `gwin1` died in `refilter!` (`W.xsn` missing from `combos` there; fixed before `gwin2`).

## 22. Well-posed group unknowns (branch `mgeg`, from mgprod 4582e2a)

Task (§21.4 item 1): replace the clamps and masks that keep an empty group from breaking the band solve (`MGCLAMP`, `MGEMIN`, `GWMIN`/`GMASK`) by a better unknown. **Status: the code change is in and
gate-clean on zie1; the zie3 gate is NOT met** (below). Runs: `/zpool/nvme/data/tabel_scratch/titan_popiii/runs/t_mgeg`.

### 22.1 Diagnosis (`MGPIV=1`, extended: it now prints the column and the row of the smallest pivots and the largest band corrections)

At the zie3 restart (`fp3a1`, 298 zones) the smallest pivots are F_g4 of zones 267–273 (1e-186; median 0.2–0.3). The row-equilibrated row of F_g4 (momentum row of the empty ionising group) has its O(1) entries in the
*grid and gas* columns (r, m: eq 1, 2 of the neighbouring zones, 0.1–0.4) and its own F column at 1e-50 … 1e-190; the columns of E_g4 and F_g4 are 1e-191 of their rows. Row equilibration cannot cure this: the
row holds terms ∝ E_g4 (1e-169 erg cm⁻³ absolute) only, and the column scales are E_g4 (the chain factor of ln E_g) and the nominal flux 1e-3 c E_g4 — the group is not determined by any equation at the level of
the other unknowns. The pivots are the product of two such tiny column scales. With the new unknowns (below) the smallest pivots on the same matrix were 2e-13 (E_g scale 1e-3 E_r), then 1.4e-50 at F_g4
(Planck-scale variant); the band correction at the restart state dropped from 7e92 (mgprod) to 17 for the E_r-scaled variant.

### 22.2 The change (touched: `MGRad.mg_update!`, `mg_dmax!`, `mg_iterate!`, `mg_newstep!` (+ new `mg_eofy`, `MGES`), `NewtonKrylov.weights`, `Trbdf2.wnorm` (group rows), `JuliaSolver.matslv!` (diagnostic only), `MGOpac` (`MGCUFL` now defined in MGRad))

The unknown of E_g is y_g = asinh(E_g/s) with the constant `MGES` = MGCUFL/c = 3.3e-71 erg cm⁻³, the energy density below which the star-light closure (`MGCUFL` = 1e-60 erg cm⁻² s⁻¹ flux floor of
q_g, T_c) no longer sees E_g. The unknown is the correction δ of y at the Newton iterate: E(δ) = E₀ cosh δ + √(E₀² + s²) sinh δ (`mg_eofy`; dE/dδ = √(E² + s²)). Above s this is ln E_g (the old unknown, to round-off:
zie1 gates below), below it linear; E_g = 0 and small negative iterates are representable. It is a parametrisation: the discrete equations and their solution are unchanged. F_g keeps its linear unknown; its column
scale is `nom = max(|F_g|, 1e-3 c ½(√(E₋²+s²) + √(E²+s²)))` (no 1e-300 floor). Deleted: `MGCLAMP`, `MGEMIN`, `MGCFL`, `GWMIN`, `GMASK` (and the Krylov update's masking of group entries).
Convergence (`mg_dmax!`) and the TR-BDF2 error (`Trbdf2.wnorm`) measure |δ y_g| itself, no weight and no floor: for E_g ≫ s it is |δ ln E_g|, for E_g ≲ s |δE_g|/s, so the weight is the variable's own
(the former weights E/(E + efl aT⁴ + MGEFL E_r) are gone; `MGEFL` remains only in the flux weights). Consequence: groups below 1e-3 E_r now count in the step size (ln E_4 limited the zie1 window before, too).

### 22.3 Gates

* MGROUPS off: bit-identical to mgprod: zie1 `S8_auto1`, 30 steps, `tstate` md5 09ce1d440694852b728938aebd08155f, `aux` md5 49955c55276492341e069dd39295910a (= `gA_ref`, §21.2a).
* NKCHECK=2 (zie1 `S8_auto1`, MGROUPS=4, NKCHECKN=3): rows > 1e-4: 264 (mgprod 262/253/227), > 1e-2: 164 (163/141/121), 2-norm rel 4.26e-5 (4.3e-5); group rows outside the front zones identical to mgprod
  (E_g1 5.7e-5, E_g2 6.1e-5, E_g3 1.5e-4, E_g4 7.2e-5, F_g1 7.4e-2, F_g4 1.9e-4; F_g2/F_g3 at the outermost interface 2.5 / 11 as before).
* zie1 window, 300 steps from `S6_auto1`, MGROUPS=4 (box loaded as before): Newton failures 30 (mgprod 42), linear solves 5158 (J_b reused 2667) against 5378 (2006), matrix-vector products 10613 (13054),
  limiter lines `ln E_4` 345 of 25 095 accepted TR-BDF2 steps (229 of 25 047), `x_H+` 21 369 (same). Simulated time ≈ 0.0095 yr against 0.0155 yr (Δt smaller by ~1.6: the minor groups now enter the error norm);
  wall 2549 s against 4392 s (different load). Not worse in failures and work, worse in Δt.
* **zie3, 40 steps from `fp3a1`, MGROUPS=4: not met.** With the new unknown the band correction is finite and the first Newton iteration "converges" (the Krylov step is ~1e-16 of weighted norm), but it does so
  without solving the group rows: GMRES returns x ≈ 0 because the preconditioned operator has a direction (E_g4, zone 214: band correction ±4e56 in y, equilibrated rhs 1e-2, diagonal 1e-49 of the row maximum)
  in which the band solve and the true J·v differ by many orders; the error estimate then sees no change and Δt grows ×5 per step (1.4e5 s … 5e10 s in 10 steps; run stopped). The old code fails loudly there
  (Newton failures), the new one silently — an acceptance of an unsolved state, which is worse. Variants tried and rejected (all on this restart): s = 1e-3 E_r (band step 17, sane; but AD J·v 1e135 at E_g2,
  zone 281 where FD gives 8e40, and GMRES again x ≈ 0; in the NKCHECK on zie1 the finite difference is NaN: an iterate with negative E_g gives NaN Eddington factors); s = Planck value b_g(T) a T⁴ (band step 1e265 in cold zones
  where b_g = MGBFLOOR); s = max(Planck, MGES) (band step −4e56 at E_g4 zone 214, diagonal 1e-49 of the row: the source of the empty group there is the H(1s) Milne recombination emission, e^{χ/kT} b_g, not the
  Planck value, so no Planck-based scale is the scale of the solution).

### 22.4 What this shows, and what is needed

1. The conditioning part of §21.4 item 1 is real and is cured by a linear variable for an empty group (pivots 1e-186 → 2e-13), but the empty group is also a problem for the Newton *step*: E_g4 must grow from 1e-150 E_r
   to its emission balance (1e-37 … 1e-11 erg cm⁻³ in the outer cloud) while a log-like variable moves ≤ e^4 per iteration (`GLOB.deltamax`); only a linear variable with a scale at the solution (E_eq,g = emission/(c κ_E,g) at
   the iterate, which includes the Milne term) takes it in one step. A scale that large exposes the 1/E structure of the closures at the floor (`MGCUFL`: q_g = max(c u, floor)/c u₀ with c u₀ at the floor; the
   colour temperature; f_g(E_g) of the formal solution), which the log variable hid by the chain factor E_g.
2. The consistent remedy is the exact band Jacobian (Task A: with J_b = J the preconditioner is exact and a Krylov x ≈ 0 cannot occur) together with a per-zone scale E_eq,g, and a convergence test on the residual,
   not only on the applied step (`dmax`), so that an unsolved state is never accepted. Neither is in this branch.
3. This branch keeps the zie1-clean unknown (constant s = MGES) because it deletes the five clamps/masks without changing zie1; it must not be used for zie3 until 22.4.2 is done.

## 23. MGROUPS at zie3: per-zone scales, a true-residual convergence test, and what the restart still needs (branch `mgprod`, mgeg merged; Task C1)

Task: make `MGROUPS=4` run 40 steps from the zie3 restart `fp3a1`, without the silent false convergence of §22.3. **Status: zie3 does not run yet (below, 23.6), but its failure is now loud and located; every defect that made it silent
or singular was found with a number and removed; grey is bit-identical; zie1 MG windows: see 23.5.** Runs: `/zpool/nvme/data/tabel_scratch/titan_popiii/runs/t_mgz3`.

### 23.1 Merge and gate 1

`mgeg` (92b6e31: y = asinh(E_g/MGES), MGCLAMP/MGEMIN/GWMIN/GMASK deleted) merged into `mgprod` (08bb63b, exact J·v): commit 7803fbf; the only conflict was the docs (both branches appended a section: kept both, §21.6 then §22). The one MGRad overlap
(`mg_esurf`) merged without conflict. **MGROUPS off is bit-identical to 08bb63b**: 30 steps from `S8_auto1`, same box, same 8 cores/threads, both trees (`g1_ref` = 08bb63b archive, `g1_off` = merge): `aux` md5 5d5f20164137bc9830390d4c783fe678, uncompressed `tstate` md5
ad9522a0446ffa9aad7f5d539fc1c256, 1135 Newton linear solves in both; and again with the final tree of this section (`g_fin`, TRTOL test active, 0 convergences refused). (The md5 pair of §21.2a/§22.3, 49955c55…/09ce1d44…, is not reproduced by 08bb63b itself on the box today:
the first step's Δt differs at the 4th digit, 4.251e6 vs 4.249e6 s, from the first attempt on, with the same checkpoint md5 7de0d647…; so that pair belongs to the earlier state of the box (the EOS/opacity caches in the run directory), not to the code.
The grey window of 23.3 reproduces the numbers of the task description exactly.)

### 23.2 What the zie3 restart showed, in the order it was found (each item: symptom, number, change)

The restart `fp3a1` is a grey checkpoint: the groups are initialised from the grey field (`mg_init_from_grey!`), with an outer cloud whose optical group alternates zone by zone between 1e-20 … 1e-24 erg cm⁻³ (zones with an excess over the CMB) and
6.5e-72 (the CMB part alone). Every item below was measured on this state (`MGPIV=1`, `NKCHECK`, `NWTRACE`; runs `r1` … `r13`, `c_*`, `z3_fin`).

1. **Scale of the unknown: per zone and group** (`MGRad.mg_scales!`, `mg_predicted!`; replaces the constant `MGES` as the scale; `MGES` stays only as the value where no scale exists). With the constant MGES the F_g rows of the cold outer zones
   had pivots 1.2e-171 (zone 245; row-equilibrated, median 0.3). The scale is s_g,k = 4π em_g/(c(κ_g + 1/(ρΔr))): the energy density that the zone's own emission (κ_P b_g σT⁴/π + the H(1s) Milne term), absorption (with the Raman absorption of the pair) and escape across the zone
   would give, with the Raman source evaluated at Ê = √(E² + s²) of the partner's first-pass scale. Both additions were forced by a measurement: the first version (emission/absorption only) left the optical group at s = 1.4e-16 against E = 6.5e-72 in the thin zone 245 (1.1e-24 with the escape term), and
   an empty partner (E = 1e-72, s = 1e-24) put the partner's column 1e51 above the group's own column in the row of E_g3 (zone 232: absolute entries 1.5e6 against 1.6e-45; pivot of F_g3 there 3.6e-57). It is a parametrisation: for every s > 0, y = asinh(E/s) is a bijection of the reals, so
   **the discrete equations and their solution do not depend on s**; s only sets the unit in which Newton, the linear algebra and the convergence measure see E_g. It is evaluated after the predictor (hook `CPLH.predicted` at the end of `TitanCore.predict!`), i.e. at the state the Newton iteration starts from and with that state's
   opacity records (the earlier placement in `mg_newstep!`, from the old-level records, gave the same values at the zones inspected). Where em ≤ 0, κ + escape ≤ 0 or s is not finite the scale is MGES (no scale exists, the choice is immaterial by the bijection); there is no other lower bound.
   Result at `fp3a1`: smallest pivots 1.3e-13 (F_r, zone 44), median 0.38 (§22.1: 1e-186 … 1e-171).
2. **NaN band correction: the Jacobian of the outer-boundary row of an empty group** (`mg_esurf`). f_x = (f E − E_b/3)/(E − E_b) in Duals divides by (E − E_b)²: for E_g4 ~ 6.7e-208 at the outer zone that underflows to 0, 68 Inf/NaN entries in row F_g4 of the boundary interface (`MGPIV: non-finite matrix
   entries 68`), the whole band solution NaN (mgprod §21.6: "band correction 1e92, non-finite Krylov start vector"). f_x is now evaluated in units of σ = max(|E|, |E_b|) (the same function, a constant of the evaluation). 0 non-finite entries afterwards.
3. **The group advection used one branch-decision id for every group** (`advect!(…, 0)` in `mg_theta!`): the limiter/upwind decisions of the Jacobian-vector product (`FREEZE = 2` replays the decisions recorded at R(x)) are keyed by (kind, id), so group g replayed the decisions of
   the last group written. Where the groups' fields are monotone alike (zie1) this is invisible; at zie3, where E_g2 alternates by 48 orders of magnitude between neighbouring zones, group 2's row replayed group 4's limiter: slope −1.5e49 and partials 4e101,
   AD J v 1.6e121 against the finite difference 2e31 in the rows E_g2 zone 280 / F_g2 zone 281 (`NKCHECK AD vs FD`: 6.5e89 and 3.6e90 of the row scale; `NKDUALPROBE`, new: the Dual arrays whose partial exceeds a threshold: `MG.erb[2]`, `MG.ersn[2]`). Ids 30 + g (energy) and 40 + g
   (flux) now. Afterwards the worst rows at zie3 are E_g1 3e-8, E_g2 9e-7 (was 6.5e89), E_g3 4.5e-5, E_g4 3.8e-6, F_g4 3e-7 (F_g1 7e-3, F_g3 2.3e-3 at zone 267 and F_g2 at the outermost interface: FD noise, 23.5), and the Krylov solve converges in 1 iteration (it did not converge in 30, x ≈ 0, before: the silent false convergence of §22.3).
4. **Growth of an empty group is linear** (`mg_eofy`): the pure sinh map applies a correction δ = 8e11 (the band step of group 3, zone 214: the linear model wants E_g3 to rise to 4.6e-19 from 1.6e-84, s = 5e-31) as E = s sinh(8e11) = ∞, and the box/trust region (|δ| ≤ 4, radius 0.5) allow e⁴ at most.
   Now E = E₀ + hδ for δ ≥ 0 (h = √(E₀² + s²) = dE/dδ), E₀ cosh δ + h sinh δ for δ < 0 (positive, = E₀ e^δ above s): the Jacobian columns are the same, only the large step differs. A parametrisation again.

### 23.3 Convergence is tested on the true residual

`newton0!` (Trbdf2.jl) declared convergence when the full Newton step was ≤ CONV, however the step was obtained. At zie3 (`r5`) the Krylov step had norm 3e-52 against a band step of 8e11 (GMRES rel. residual 0.99999 after 30 iterations), dmax = 1e-30, and Δt grew
×5 per step: the rows were not solved. Now, after the step test is met, the boost iteration (a full Newton iteration whose base state is the state just reached) measures the **true residual of that state**: max over the active rows of |R_r|/max_c|J_b,rc|, the row in units of its own
largest band-Jacobian entry, i.e. the smallest correction of its most sensitive unknown (δ ln x, δy_g, δF/nom) that would cancel it: the unit of `dmax`, no weight, no floor (`NewtonKrylov.trueres`, set in `krylov!`; row and zone in the `NWTRACE` lines). The solve is converged only if this is ≤ CONV
(`Trbdf2.TRTOL` = 1, a constant); otherwise the iteration goes on from the boosted state (up to NITER; counted, `TRSTATS`, printed at the end of the run) and the accepted step's value is printed in the `DTERR` line (`Newton true residual`). The Newton failure is then loud.
Choice of the row scale: the largest entry of the band row is what the solver itself equilibrates by (`bandlu`), it needs no model of the unknown's size, and a row whose only terms are ∝ an empty group's E_g (the row of §22.3) is judged by its own terms.
**Grey window** (300 steps from `S6_auto1`, production settings; `w1_grey` measured with the test off, `w2_fin` with it on): in 643 converged Newton solves the residual of the converged state is median 2.0e-7, 99 % 2.1e-4, **max 1.35e-3 = CONV/7**; the test at CONV refuses none (0.1 CONV would refuse 1 of 643). With the test on (`w2_fin`) the window is the same run: 62 failure lines, 12 247 solves (2 079 reused), 21 726 products, Δt median 3.3e6 s, 31.72 yr, and the final checkpoint is byte-identical to `w1_grey` (`aux` md5 3686920287fa…, `tstate` md5 6b38ed27a226…): where the rows are solved the test changes nothing.

### 23.4 E_r and F_r are not unknowns under MGROUPS (Task item 4)

Finding (zie1 `S8_auto1`, MGROUPS=4, `NKCHECK=2 NKROWPROBE=2`, row F_g4 of zone 40, 2.6e-3 of the row scale): the exact product has columns of E_r (zones 38, 39, 40, 41: AD +5.6e26, −3.4e27, −4.6e26, +5.0e26) where the finite difference through `update!` has 0, −5.4e26, −1.5e27, 0 (FD(ε) and FD(ε/10) agree to 1e-3).
E_r was a second, redundant unknown: the grey row was E_r − Σ E_g (linear, an identity to round-off after one Newton step of E_r(1 + δ), but not in the fields the nonlinear group update gave), and everything of the grey system that reads E_r read the unknown, while the group rows read
the groups. **E_r (and F_r) is eliminated:** in the residual E_r = Σ_g E_g, F_r = Σ_g F_g wherever the grey system reads them (`MGRad.mg_esum!`, after `mg_iterate!`), their rows (interior, boundary and ghost: the ghost unknowns must stay in a row or the band matrix is singular, as the first version
showed) are the identities R = δ, and `mg_update!` sets the arrays to the sums after the group update (E_r, F_r corrections are 0.0 in every `NWTRACE` line). The discrete solution is unchanged (the grey rows see the same sums); the Jacobian loses the E_r columns; nothing else of the matrix changes.
Check (`c_mg2`, same state): the E_r columns of the row are gone (E_r, F_r: Dirichlet rows, 229 rows left out of the comparison instead of 25); the mismatch of F_g4 zone 40 remains, 3.5e-3, now on the group columns: E_g2 zones 39, 40, 41 (AD −2.1e27, −1.1e27, −6.2e26; FD −7.1e26, −1.9e27, 0) and E_g3 zone 39 (AD −4.6e26, FD −7.9e25), i.e.
a dependence that the Dual evaluation has on the groups' fields of zones 39–41 that the Float64 `update!` path does not propagate to this row (not traced further; candidates: the star-light state of the coupled zones, refreshed once per update in Float64). The error norm of the TR-BDF2 step lost its E_r term (δE_r = 0): the group that carries E_r
(E_g1 in the cloud, y = ln E_g1 above its scale) limits instead; limiter statistics of the MG window: E_g4 (unknown 16) 350 of 25 099 accepted steps (345 of 25 095 in §22.3), E_r 1001 (the history restored from the checkpoint, none added), so the control of Δt is where it was.

### 23.5 Gates

* **MGROUPS off**: bit-identical to 08bb63b (23.1), and with the final tree.
* **NKCHECK=2, grey `S8_auto1`** (`c_grey`, 3 iterations): rows > 1e-4: 13 (11 at the second check), median 3.3e-11, 2-norm 1.6e-10, worst F_r zone 101 2.4e-3, every other equation ≤ 1.0e-5: the table of §21.6 unchanged.
* **NKCHECK=2, MGROUPS=4 `S8_auto1`** (`c_mg`, `c_mg2`): every equation of the hydro and the energy rows ≤ 1.6e-6 (x_H⁺ 9.0e-6, x_H₂ 3.6e-7); the 2-norm of AD − FD is 4.5e-7 (it was 1.7e-10), **proportional to ε (4.5e-8 at ε/10, 5.2e-9 at ε/100, 4.5e-6 at 10ε)**: the finite difference of y_g = asinh(E/s) with s ≫ E (empty groups, s the local balance) is a step
  of 1e-5 s in E, far beyond E itself, in the nonlinear star-light closures; the exact product is not the quantity that changed (the AD product is repeatable to 0). Outer-interface flux rows (F_g1 2.1e-2, F_g2 0.05 – 0.4, F_g3 0.8 – 8.2, zone 101): row scales 8e2, 9e-1, 2e-5; the finite difference
  disagrees with itself there (F_g3 zone 101, column r zone 46: AD +1.4e-8, FD(ε) −4.6e-4, FD(ε/10) −8.8e-5): round-off of the formal solution (1e-6 of the field) against a row 1e-5 of the flux scale: FD noise, as in §21.6. F_g4 zone 40/41: 3.5e-3 / 2e-3 (23.4).
* **zie1 windows (300 steps from `S6_auto1`, production settings, 8 cores, box loaded)**:

| run | Newton failure lines | linear solves (J_b reused) | matrix-vector | Δt median / min / max [s] | simulated time | wall [s] | convergences refused |
|---|---|---|---|---|---|---|---|
| grey, 08bb63b (task description) | 62 | – | – | 3.3e6 | 31.7 yr | – | – |
| grey, `w1_grey` (this tree, test measured, off) | 62 | 12 247 (2 079) | 21 726 | 3.3e6 / 7.6e5 / 1.4e7 | 31.72 yr | 1 439 (compile in the first 715 s) | – |
| MGROUPS=4, mgprod 08bb63b (§21.3) | 43 | 5 378 (2 006) | 13 054 | 6e2 – 2.8e3 | 0.0155 yr | 4 392 | – |
| MGROUPS=4, mgeg 92b6e31 (§22.3) | 30 | 5 158 (2 667) | 10 613 | – | 0.0095 yr | 2 549 | – |
| MGROUPS=4, **this tree** (`mw_fin`) | 31 | 5 295 (2 671) | 10 491 | 240 / 7.4e-4 / 2.1e3 | 0.0090 yr | 1 449 (compile in the first 931 s) | 0 of 706 |
| grey, **this tree**, test on (`w2_fin`) | 62 | 12 247 (2 079) | 21 726 | 3.3e6 / 7.6e5 / 1.4e7 | 31.72 yr | 1 425 | 0 of 643 |
The MG window is not worse than mgeg's in failures (31 against 30) and work (5 295 against 5 158 solves, 10 491 against 10 613 products), and it passes through the same transient: the first step from `S6_auto1` needs 16 failed attempts (Δt 1.76e6 s ÷ 4 per attempt, accepted at 7.4e-4 s) in mgeg's window and in this one (7 in mgprod before mgeg), then Δt grows ×3 per 10 steps to 2.1e3 s. True residual of the converged states in this window (706 solves): median 3.9e-5, 99 % 7.4e-4, max 1.06e-3 = CONV/9; the test at CONV refused none.

### 23.6 zie3: status and what is still missing

`z3_fin` (the final tree; `fp3a1`, MGROUPS=4, 40 steps requested): **no step accepted.** Attempts 1 – 11 (Δt 1.63e4 s, ÷4 per attempt, down to 1.6e-2 s; the run was then stopped by hand, 60 attempts would follow at 1 min each) all fail after the 25 Newton iterations: GMRES converges in 1 iteration (relative residual 4e-10 – 6e-3 over the 273 Newton iterations of the 11 attempts), the step is cut by the trust region (λ = 0.125, radius 0.5; box |δy| = 4 reached at E_g2 zone 214, E_g3 zone 214/113) and the true residual of every iterate is 0.15 – 1.05 (rows: F_g2 zones 218 – 254 (153 of 273), E_g3 zone 214 (71), E_g2 zones 251 – 261 (28), F_g4 zone 114 (11)): the test refuses every convergence, as it must (before: dmax = 1e-30, "converged" at the first iteration of every attempt).
The step is not small because the system asks for it: the band step is E_g3 zone 214: δy = 8.4e11 (E → 4.6e-19 from 1.6e-84; s = 5.4e-31) at Δt = 1.6e4 s, and still E_g2 zone 255: δy = 3e5 at Δt = 1 s (attempt 8 of `z3_fin`; the hydro corrections of that iteration are ≤ 7e-7). At Δt = 1 s the group rows must be nearly trivial, so a term of the rows is far
above the scale s of those zones. Tested and excluded: the chemistry's energy moves of group 2 (RAYQ = 0, GASQ = 5e-214 erg cm⁻³ s⁻¹ at zones 214 and 255) and the line cooling of group 1 (1.2e-17 at 214), added to s by magnitude (`r14`: the first band step is unchanged, E_g3 zone 214: 8.4e11; the terms were removed again);
the Raman balance (record at zone 214: κ_Ram C = 1.5e-19, κ_Ram ω = 0.103 cm² g⁻¹, partner E_g2 = 1.4e-11: s_3 = 5.4e-31 is that balance, escape included). What `MGPIV` shows is the structure of the row: the band diagonal of E_g3 zone 214 is 4.2e-16 of the row maximum (equilibrated rhs 4.1e-8), and the absolute entries of the E_g3 row at zone 232 are 1.5e6 in the column of E_g2 and 1.6e-45 in its own.
**Not found**: which term of the E_g3 row has that size. Next step: the full row at zone 214 (`NKROWPROBE=1 NKROW=14,214` lists the band against the finite-difference entry of every column; it needs 4900 products, ~40 min: restrict it to a window of zones), then decide whether s must contain it or whether the initial group partition of a grey restart must be replaced. Until then use MGROUPS from a
checkpoint that carries group fields (`aux` of a MGROUPS run), as zie1. (The first step of the zie1 window from `S6_auto1`, also a grey checkpoint, needs 16 failed attempts (accepted at Δt = 7.4e-4 s) in mgeg's window and in this tree alike, 7 in mgprod before mgeg: the same transient on a state where it ends.)

**Touched functions**: `MGRad`: `mg_scales!` (new), `mg_predicted!` (new; `mg_newstep!` split), `mg_eofy`, `mg_update!`, `mg_dmax!` (doc), `mg_iterate!`, `mg_esum!` (new), `mg_esurf` (σ scaling), `mg_theta!` (advect ids), `mg_rows!` (E_r, F_r identities), `MGSC` (new), `mg_alloc!`; `TitanCore.predict!` (hook `predicted`);
`TitanResidFast.residual!` (`mg_esum!`); `Trbdf2`: `newton0!` (true-residual test), `TRUERES`, `TRLAST`, `TRTOL`, `TRSTATS` (new), `wnorm` (comment), the `DTERR` line; `NewtonKrylov`: `trueres` (new), `krylov!`, `check!` (`NKDUALPROBE`, new); `JuliaSolver.matslv!` (`MGPIV` diagnostics); `popiii_m2c`: the CPLH tuple (`predicted`), the end-of-run report.
No new environment switch (`MGPIV`, `MGPIVZ`, `NKDUALPROBE` are diagnostics; `TRTOL` is a constant).

## 24. zie3: the group scales omitted three sources (branch `mgprod`, mgxh merged; Task C3)

### 24.1 Merge
mgxh (54814fc, §21.7) merged into mgprod a1a2ff4 (9a4c8d3). Only this file conflicted (kept both sections, §21.7 before §22). Gates: grey NKCHECK=2 from `S6_auto1` = §21.7's (3 rows > 1e-4, 2-norm 1.5e-10, z_H worst 1.5e-10); the grey window is below. MGROUPS-off is not bit-identical to a1a2ff4 (mgxh changes the grey unknowns).

### 24.2 The 1e12: the terms of the E_g rows that `mg_scales!` did not contain (probe `MGROWPROBE="g,zone;..."`: every term of the row at each Float64 evaluation, and the scale's inputs; diagnostic)
`c3_b`, attempt 1, old state, Δt = 1.63e4 s (units erg s⁻¹ per zone):

| row | time | div | absorb c κ E ρ V | emit | xfer (Raman) | **chem + cycle heat cq + yq** | **advection ṁ·erb** | s used |
|---|---|---|---|---|---|---|---|---|
| E_g2 z255 | 0 | 2.0e20 | 1.9e-33 | 1.1e15 | −1.6e-46 | **−1.70e27** (= res) | ~0 | 1.3e-32 |
| E_g3 z214 | 0 | −3.7e-40 | 8.9e-45 | 2.6e-59 | 4.5e13 | 0 | **−3.8e22** (= res) | 5.4e-31 |

* **E_g2 z255**: the row of the group MGQG (Lyα) carries the chemistry and cycle heat `cqheat + yqheat` (1.7e27 erg s⁻¹ = 4e-27 erg cm⁻³ s⁻¹ at T = 180 K, ρ = 8e-21): the whole residual. The scale (emission + Raman) did not contain it; §23.6 had tested RAYQ, GASQ and the line cooling, not cq/yq. E_eq = q Δr/c = 1.9e-20 against s = 1.3e-32: **1.4e12**. It is Δt-independent (at Δt = 1 s: δy = q Δt/s = 3e5): a source, not a time-step artefact.
* **E_g3 z214**: the energy carried by the outflow of 2.6e22 g s⁻¹ (`dmdt`, upwind `erb` = the inner neighbour's E/ρ = 1.4 erg g⁻¹): zones 212 – 213 hold E_g3 = 1.7e-16, 1.2e-16 erg cm⁻³, zone 214 holds 1.6e-84, 215+ less (a photon front 68 decades high in one zone). The advective term is 3.8e22 erg s⁻¹ against an own-field coefficient c κ ρ V = 5e39: E ≈ 4e-19 against s = 5e-31. The Raman balance that §23.6 had identified as s was right and irrelevant.

### 24.3 Change (scale only: any s > 0 is the same discrete solution, §22)
`MGRad`: `mg_scales!` now has (i) `mg_sources!`: |cq + yq| (booked `CQB`, `YQB`), |RAYQ|, |GASQ| for the group MGQG and |MGLCO| for the coupled zones' line cooling into MGLG, per mass, added to 4π em; (ii) the time term in the denominator: κ_g + 1/(ρΔr) + 1/(cρΔt) (the zone's implicit one-step solution, the part of the balance that a step of length Δt can reach: at zie3 c κ ρ = 2e-7 s⁻¹ against 1/Δt = 6e-5 s⁻¹); (iii) `mg_advscale!`: the mass-flux inflow ṁ·(E/ρ)_up/m and the free-streaming bound c E_nb/(ρΔr) of the two neighbours, the neighbour's value √(E_old² + s²) (as the Raman partner), swept up and down the grid so that chains of zones are covered (the cascade 214 → 215 → 216 …: with the advection alone the next zone's step was 3.9e9 → 3e7, the time term and the transport bound bring it to O(1)). No clamp, floor or switch.
Result at zie3 attempt 1 (`c3_f`): largest band step 3.9e9 (E_g3 z215) → 2 – 3 (all of E_g2/E_g3 O(1)); the E_g3 z214 and E_g2 z255 steps that were 8e11 and 3e5 are gone. **zie3 still does not run**, for a different reason, found with the probe:

### 24.4 What remains at zie3: the trapezoid stage of TR-BDF2 and a partition that is 6 – 100 decades off equilibrium
E_g4 zone 111 – 116 (`c3_g`): κ_E,g4 = 4.4e5 cm² g⁻¹ (neutral H), c κ ρ Δt = 1e11 ≫ 1, E_old = 2.6e-11 (the Planck fraction of the grey field at T_eff = 4831 K, `mg_init`), the group's balance s = 2.7e-17. The first stage is θ = 0.5: the discrete solution of the stiff absorption row is E_new = −E_old + 2E_eq ≈ −2.6e-11, i.e. **negative** and 1e6 above s. The unknown y = asinh(E/s) can represent it only as −asinh(…) → the requested δy grows 1.5× per iteration (−2, −2.65, −3.7 … −246 … −1.6e5 over 25 iterations, E_g4 zones 113 – 116, then 160 – 169) while the box (|δy| ≤ 4, radius 0.5 → λ = 0.125) lets E decay by e^{-0.5} per iteration. It is a property of the discrete system (the same row at an equilibrated start has E_new = E_old), not of the scale: **a grey restart needs an initial partition that is in local balance in the opaque zones** (E_g = balance value where the group's optical depth from the source ≫ 1, the Planck fraction of the grey T_eff only where it is thin), or a first stage with L-stable damping. That is physics of the restart, not a consistency bug: not changed here (brief: report first). Until then use MGROUPS from a checkpoint that carries group fields.

### 24.5 Gates
* zie1 grey window, 300 steps (`w_g`): 65 failures, linear solves 11905 (J_b reused 2125), matvecs 21811, Δt 4.3e5 – 3.0e6 (median) – 2.1e7 s, 25.4 yr: **= mgxh** (the merge is faithful).
* NKCHECK=2, `S6_auto1`, grey (`k_g`): 3 rows > 1e-4, 2-norm 1.5e-10, z_H 1.5e-10, F_r 7.8e-4 (zone 101): **= mgxh**.
* NKCHECK=2, MGROUPS=4 (`k_m`): rows > 1e-4: 259 (mgxh 70), 2-norm 4.5e-7 (1.8e-10): **not met as a match**: E_g3 zone 49 1.0e3 (AD +1.3e42, FD −3.5e45: the band row is ~0 there), z_H 2.5e-7, T 1.2e-6, x_H₂ 0.5 (zone 51); the other rows are mgxh's. Cause not verified: the larger s makes the FD perturbation (δy = 1e-5 in units of h ≈ s) a large fraction of E₀ ≪ s in the empty zones, where the rows are nonlinear in E (branch decisions of the limiter, the gas's star-light rates) — a finite-difference artefact of s/E₀, to be confirmed with ε/10 (not run).
* zie1 window from `S6_auto1`, MGROUPS=4, 300 steps (`w_m`): 29 failures (mgxh 32, mgprod 43), Δt 7.2e-4 – 3.6e3 s, median 7.2e2 (1.2e3), 0.009 yr (0.011); linear solves 5012 (J_b reused 2555), matvecs 9402 (5142 / 2187 / 12600).
* zie3 MG 40 steps (`c3_f`, `c3_g`): no step accepted (§24.4).
Runs: `/zpool/nvme/data/tabel_scratch/titan_popiii/runs/t_mgz3` (`c3_a`…`c3_g`, `k_m`, `k_g`, `w_m`, `w_g`).

## 25. Grey to MGROUPS restart: the balance split; the NKCHECK regression is finite-difference truncation (branch `mgprod` from 6f59f18; Task C4)

### 25.1 The restart split (Tom's decision, 23 Nov)
`MGRad.mg_init_from_grey!()` (the T_eff-Planck split, `Ts`, the photosphere search, the `lit` rule and the CMB/excess partition are deleted from it and from `popiii_m2c.mg_install!`; no option keeps them). In every zone (ghosts: the nearest zone's balance, their own E_r), no threshold:
E_g ∝ b_g = j_g/(c κ_E,g), j_g = κ_P,g b_g(T) σT⁴/π + the Milne term (the emissivity of the group row), κ_E,g the row's absorption (record MGVN via `mg_level`, the expressions of `mg_rows!`/`mg_scales!`), rescaled so Σ_g E_g = E_r (grey). Raman and H₂ exchange are not in b_g (they have no partner field yet).
F_g = F_r w_g/Σ w, w_g = ½(E_g,k−1 + E_g,k) of the two zones of the interface (Σ F_g = F_r exactly, round-off to group 1). No more consistent alternative was found: the group's own quasi-static flux row (F_g ∝ −∇(f E_g)/χ_g) does not sum to F_r and is not defined in the thin zones (not tested).
Order: the records MGVN are filled first (`nloc_reset!`, `mg_fill!`), then the split (the records do not depend on the group fields). The restart from a checkpoint with group fields is unchanged.

### 25.2 NKCHECK=2 with MGROUPS=4: truncation of the finite difference, not a missing derivative
Worst row E_g3 zone 49 (`c4_km`, new split, `S6_auto1`): AD +1.19e42, FD −2.05e45 (6.0e2 of the row scale 3.4e42). Central FD error of that row at ε × (100, 10, 1, 0.1, 0.01, 1e-3, 1e-4) = 2.8e2, 1.9e2, 6.0e2, 2.3, 1.95e-2, 1.95e-4, 1.96e-6: saturated (FD ≫ AD) above ε, then **∝ ε² below ε/10** (central difference), AD constant: FD converges to AD. (x_H₂ zone 51: 0.50, 0.28 at ε/100, 2e-10 at ε/1e3.) The scale s is a constant of the step (`mg_predicted!` once per step, after the predictor; nothing in the residual, the update or the Jacobian reads s as a function of the iterate), so there is no missing derivative:
the finite difference of y = asinh(E/s) with s ≫ E in an empty group moves E by h ε v = s ε v ≫ E (docs §23.5).
Diagnostic change only (`NewtonKrylov.check!`): the direction v of the group energy unknowns is taken in units of the group's own field, E-rows v ← v |E|/h (so ΔE = ε|E| v), F-rows v ← v min(1, |F|/nom); the same v for AD, FD and the band product. Nothing else uses it (the Krylov products are exact AD).
Result (`c4_km2`, E rows only): rows > 1e-4 of the AD−FD comparison 43 of 1440 (145 before), the E_g3 and x_H₂ rows are gone from the list, worst = F_g2 zone 101, the outer interface (row scale 7.7e-6: FD round-off of the formal solution, as §21.6/§23.5), E_g rows ≤ 1.1e-6, F_g3 7.3e-3, F_g1 8.9e-4; 2-norm 2.3e-7, still ∝ ε (2.3e-8 at ε/10, 2.1e-9 at ε/100: the remaining part is the F rows).
Tried and removed: the same scaling of the F unknowns (v ← v min(1, |F|/nom), `c4_km3`) did not help: 59 rows > 1e-4 (43), 2-norm unchanged 2.3e-7, F_g3 zone 94 4e-2: the F rows of empty groups are tiny and sit at the round-off of the difference. The 2-norm 2.3e-7 (grey 1.5e-10; mgxh MG 1.8e-10) is therefore a truncation floor of the FD reference for the F rows of empty groups, not of the exact product (repeat-identical, ε/10 and ε/100 give 2.3e-8, 2.1e-9).

### 25.3 C1's "linear growth of an empty group" and E < 0
`mg_eofy` is a bijection of the reals for every E₀ (also E₀ < 0): δ ≥ 0: E = E₀ + hδ onto [E₀, ∞); δ < 0: E = E₀ cosh δ + h sinh δ = s sinh(asinh(E₀/s) + δ) onto (−∞, E₀); h = √(E₀² + s²) > 0, slope h on both sides at δ = 0 (C¹). So the unknown is not restricted to E ≥ 0 and the Jacobian columns are those of E in units of h. No path forbids E_g < 0 at an iterate: the star-light closure floors c(E_g − E_cmb b_g) at MGCUFL (a `max`, finite), `mg_dmax!`, `mg_scales!` (hypot) and the advection scale use |E|; the formal solutions read the Eddington factors of the start of the iterate (frozen). Negative iterates are therefore allowed; what they cost is physics (below), not definition.

### 25.4 Gates
* **MGROUPS off bit-identical to 6f59f18**: 30 steps from `S6_auto1` (`c4_gref` = archive of 6f59f18, `c4_gnew` = this tree): `snaps_*.jls` md5 c29cb20d75df177176ca6d73670f78f7 in both, 1176 linear solves (208 J_b reused), 2148 matrix-vector products in both.
* **NKCHECK=2 grey** (`c4_kg`): rows > 1e-4: 3 of 845 (F_r zone 101 7.8e-4), 2-norm 1.5e-10: = mgxh/§24.
* **NKCHECK=2 MG**: 25.2.
* **zie1 MG window, 300 steps from `S6_auto1` with the new split** (`c4_wm`; §24 `w_m` in brackets): Newton-failure lines 20 (21, same grep), linear solves 5240 (5012; J_b reused 2608 (2555)), matrix-vector 11 488 (9402), Δt of the 16 sampled DTERR lines min 2.7e-4 (7.2e-4), median 1.4e3 (7.2e2), max 2.8e3 (3.6e3) s, true-residual test refused 1 convergence of 5240 (largest 1.2e-2; before: 0), wall 25 min vs 24 (incl. compile). The first-step transient is the same kind as before; the accepted-step limiting variables E_g4 38 (205), z_H 263 (126). The grey window is unchanged (bit-identity above; `w_g`: 65 failures, 11 905 solves, Δt median 3.0e6 s, 25.4 yr).
* **zie3, MGROUPS=4, 40 steps from `fp3a1`** (`c4_z3`): **no step accepted** in 46 attempts (Δt 1.6e4 s ÷4 per attempt; stopped by hand). Limiting: E_g4 (unknown 16) zones 111–120 (δy at the box |δy| = 4: 228 of 600 iterations zone 114, 94 zone 113), true-residual rows F_g2 zone 299 (early attempts, 272 iterations) and F_g4 zone 113 (213), z_H zone 113 (−0.5 per iteration).
Probe (`c4_z3p`, `MGROWPROBE`, first evaluation of E_g4 zone 113, Δt 1.63e4 s): absorb 1.42e26, emit 2.69e25, div −8.3e24, advection −1.7e16 (erg s⁻¹): **the group is not in balance**: E_g4 = 3.28e-16 is 5.3× E_eq = 4π j/(cκ), because Σ_g E_g = E_r pins the level to the grey field while b_g only gives the shape (E_r is 5× above Σ_g E_eq,g in this zone); the trapezoid stage then wants E_new = −E_old + 2E_eq < 0 (§24.4). Second finding: F_g4 at the interface 113 is 0.103 against c E_g4 = 9.8e-6 (1e4 × the causal bound): the arithmetic mean of E_g over the interface's two zones carries the weight of zone 111/112 (E_g4 = 4.4e-11, the ionised zone) across a 5-decade step in E_g4. Neither follows from a bug in the split; both are properties of "E_g ∝ b_g, ΣE_g = E_r". What would remove them (not done: not asked): the level of E_g set by the balance itself (Σ E_eq ≠ E_r changes the grey field), and an F_g that respects |F_g| ≤ c E_g (an upwind/donor share instead of the mean).
Runs: `/zpool/nvme/data/tabel_scratch/titan_popiii/runs/t_mgz3` (`c4_km`, `c4_km2`, `c4_km3`, `c4_kg`, `c4_gref`, `c4_gnew`, `c4_wm`, `c4_z3`, `c4_z3p`).

## 26. A consistent initial radiation state: the radiation rows solved at the held gas state (branch `mgprod` from c8bc41b; Task C5)

### 26.1 The solve (Tom's decision, 23 Nov): what enters
A MGROUPS run that starts from a checkpoint (or the IC) without group fields keeps the §25 split only as the Newton initial guess. Before the first step (`popiii_m2c.mg_radsolve!`, run once inside the first call of the step function, after `cpl_prepare!` so that the chemistry's per-step records exist; the first step's own `cpl_prepare!` then runs again with the solved fields) the whole gas state is held (r, m, ρ, u, T, x_H⁺, x_H₂, E_r, F_r: rows and columns of the unknowns 1 … 9 removed from the band Jacobian, `TX.mg_restrict_band!`: identity rows with zero right-hand side, group rows without their gas columns) and **only E_g, F_g of all groups and zones (ghosts included) are solved**, by the production Newton iteration (`Trbdf2.newton0!`: GMRES with the exact AD J·v on the group unknowns only, `NewtonKrylov.RADONLY`, preconditioned by the restricted band LU; the unknowns y = asinh(E/s) with s = `mg_scales!` and F/nom, trust region and box as in a step), to the true-residual test of §23.3 (max_r |R_r|/(largest band entry of the row) ≤ CONV = 0.01 and the correction measure dmax ≤ CONV). The cap on the iteration count is 1000 (`MGRSNITER`; the trust region |δy| ≤ 4 · λ lets an E_g that is 20 decades too high fall by e^-0.5 per iteration, see 26.3).
Rows (`MGRad.mg_rows!`, nothing new): the group energy row E_g = ∇·F_g (area-weighted) + f_g E_g ∇·u + (1 − 3f_g)½ (μ) E_g u/r ΔV + c κ_E,g E_g ρΔV − 4π j_g ρΔV (emission: κ_P,g B_g(T) plus the Milne term) − Raman exchange + [group MGQG] RAYQ, GASQ, chemistry and cycle heat cq + yq of the iterate − [group MGLG] the line cooling of the coupled zones + the advected energy ṁ·(E/ρ)_upwind through both faces (ṁ from x_me − x_me,old over Δt as in a step: the held state's own mass flux); the group flux row (momentum) ∇(f_g E_g) + (Eddington/geometry terms) + the drag χ̄_g ρ F_g/c, the FLUXTIE closure with the group's h_g and tie weight, the advected flux term, the outer boundary and the centre rows. The opacity records and Eddington factors are those of the iterate (as in a step). **Removed: the group rows' own time derivatives** — (E_g ΔV − E_g,old ΔV_old)/Δt, the flux inertia (q F)/(2c²Δt) and the grid term (rⁿ − r_old)/Δt of the tie (`MGSTEADY`: Δt → ∞ in those three places, a `Ref` set only inside the solve); θ = 1, so no old-level quantity enters (θ-mixed opacities/emission use the new level). **Kept as in a step with the held gas state**: everything that is not a time derivative of E_g, F_g, including the chemistry's heat terms cq + yq, RAYQ, GASQ of the zone (evaluated with the step's Δt and the zone's chemistry record: they are the gas state's own fluxes, not time derivatives of a radiation unknown) and the ṁ·erb advection through the faces.
The steady system was not singular in any zone of the three states tried (zie1, zie3): every group has c κ_E,g ρ > 0 on the diagonal of its E row and χ̄_g ρ > 0 on its F row; no implicit-Euler fallback with a large Δt was needed (the fallback criterion, had it been needed, was Δt = the largest of the zones' light-crossing and absorption times, 1/(c κ_E,g ρ), not tuned).
After the solve the old level is the new one (E_g, F_g and the grey E_r, F_r (= Σ_g), the opacity records) and `mg_newstep!` recomputes the scales; the report line prints ΣE_g − E_r(grey) integrated over volume against the gas internal energy and the sum internal + kinetic + radiation (gravitational energy not included), and the largest |F_g|/(c E_g).
Touched: `MGRad.mg_rows!` (`dts`), `MGSTEADY`, `mg_restrict_band!` (new); `NewtonKrylov.RADONLY`, `activeset`; `popiii_m2c.mg_radsolve!` (new), `mg_install!` (first-step hook; NKCHECK is suspended inside the solve). MGROUPS off: no changed line is reached.

### 26.2 Results
| state | Newton | ΣE_g − E_r (grey) | per total | largest |F_g|/(c E_g) |
|---|---|---|---|---|
| zie1 `S6_auto1` (`c5_a`, `c5_wm`) | converged, 55 iterations, true residual 1.7e-4, 338 s (8 cores) | −1.00e49 erg of E_r = 8.84e51 (−1.1e-3); gas internal 4.47e50 (−2.2e-2) | −1.1e-3 of internal + kinetic + radiation 9.28e51 | 0.98 (group 3, interface 100; mean of the two zones), 0.79 (larger-zone normalisation) |
| zie3 `fp3a1` (`c5_z3b`) | converged, 108 iterations (first attempt with the cap at 100: failed at it 101 with |δ|_W 4e22 → 1.8e3, front of E_g3 moving outward 1 zone per iteration; not a singular system), true residual 1.9e-3, 379 s | +1.36e51 erg of E_r = 7.49e51 (**+18 %**); the gas internal energy variable is −1.1e49 (negative: TITAN's egn at zie3 includes the potential), per internal + kinetic + radiation 7.48e51: +18 % | | 1.0 (group 2, interface 298); 0.92 (zone-max normalisation) |
Group 1 (IR) gains 18 % at zie3 (7.49e51 → 8.85e51 erg), group 2 (Lyα) grows 100× (3.1e43 → 4.5e45), group 3 and 4 unchanged to 1e-5: the held gas state emits (line cooling into group 1, κ_P B) more than the grey field and its split carried; at zie1 group 2 and 3 rise by 4 and 3 decades from the split while E_r changes by 0.11 %. The causal bound is met to 0.1–2 % (|F_g| ≤ c E_g).

### 26.3 zie3 MG, 40 steps from `fp3a1` (`c5_z3b`; §23.6, §24.4, §25.4: no step accepted in 46 attempts)
**40 steps accepted, 1 Newton failure** (step 5742, E_g4/x_H⁺ zone 111 at the box: Δt 1.05e4 → 2.6e3 s, then accepted), after the solve of 26.2. Δt of the 40 accepted steps (full Δt = TR-stage Δt/γ): min 4.5e3, **median 9.4e3**, max 2.8e4 s (the first); the limiting unknown of the accepted steps is E_g4 (unknown 16, zones 111–116) in 37 of 40 (DTERR counters), Δt at the last steps 8.6e3 s, err 0.43 (E_g4 zone 111). 1542 Newton linear solves, 3702 matrix-vector products, 0 GMRES non-convergences. The first attempt with the iteration cap at 100 (`c5_z3`) failed in the solve at iteration 101: dmax = 4 (the box) in every iteration, |δ|_W falling 4.5e22 → 1.8e3 — E_g3 of zones 150 → 247 being brought down by e^-0.5 per iteration: slow, not stuck (cap now 1000; the solve needs 108).

### 26.4 Gates
* **MGROUPS off bit-identical to c8bc41b**: 30 steps from `S6_auto1`, `snaps_*.jls` md5 **c29cb20d75df177176ca6d73670f78f7** in this tree (`c5_gnew`) and in c8bc41b's (`c4_gnew`, §25.4; = 6f59f18's `c4_gref`).
* **NKCHECK=2 grey** (`c5_kg`): rows > 1e-4: 3, 2-norm 1.5e-10 (= §25.4). **MG** (`c5_km`, after the solve): E_g rows ≤ 1.1e-6, F rows at the outer interface (zone 101: F_g2 11.8, F_g3 0.46, F_g1 6e-3; the round-off of the formal solution as §21.6/§25.2), z_H 1.3e-10, T 7.7e-7, 2-norm **2.3e-7 = §25.4**.
* **zie1 MG window, 300 steps from `S6_auto1`** (`c5_wm`; `c4_wm` in brackets; the solve of 26.2 first): sampled Δt min 7.7 (2.7e-4) s, median 1.3e3 (1.5e3), max 3.2e3 (2.8e3); limiting z_H zones 45/46 in 12 of 15 sampled lines (12 of 16); the true-residual test refused 0 convergences of 4977 (1 of 5240); 4977 linear solves (5240). **The brief says S6_auto1 carries group fields: it does not** (log: "fields from the grey field"; §25 already ran it through the split); the solve therefore runs there, and the window is unchanged within noise. A checkpoint that carries group fields (`c5_a` saved one) takes the old path (no solve).
* **MG from the IC** (`popiii_m2c.jl lines 128`, stack defaults of zie1's run.env, 3 steps, `c5_ic`…`c5_ic4`): **step 1 is not accepted: the radiation solve fails at its second Newton iteration** (it never reaches a step). Probe (`MGROWPROBE`, `MGPIV`, `NWTRACE`): iteration 1 is a linear step of the E_g2 (Lyα group) rows of the inner zones 1–5 from E = 4.9e-19 (s = 4.2e-7) to **E = −8.0e-10 erg cm⁻³** (|δy| < 0.45 by the trust region in the F rows, but E_g2 is in the linear regime below s: §25.3), and the group's Eddington factor f_g of the next evaluation is NaN there (`adv NaN` in the row, 280 non-finite band entries, 7 non-finite right-hand sides in E_g2/F_g2 of zones 1, 2, 3, 5; then ε = NaN in the Krylov step: "non-finite J v"). The negative E_g enters `mg_eddfac!` (formal solution of the group at the iterate); at zie1/zie3 no zone reaches E_g < 0 in the solve. Not fixed here (a clamp or floor is excluded; the options are a formal solution that is defined for E_g ≤ 0, i.e. one that reads |E_g| only through its own ratios, or the continuation of the solve from the grey Δt-limited rows). The IC carries a first Δt of 1.5e9 s, so the cq + yq chemistry terms of the held non-equilibrium IC gas are large (heat −158.7 erg s⁻¹ per zone 1 at the first iterate).

### 26.5 Why zie1 MG Δt ≈ 1.4e3 s against grey 3e6 s (diagnostic only; the limiter re-identified on c8bc41b + this solve)
Limiter (`c5_wm`, `c5_dA`): z_H, zones 45 and 46 (the ionisation front), 54 of the last 60 steps of `c5_dA` (the same as §21.7). Evidence (`c5_dA`: 120 steps, `DTERRTRACE=1 DTERRDIAG=1 DTERRDIAGZ=44,45,46,47`; the stage derivatives z1 (FSAL), z2 (TR stage), z3 (BDF stage) of the conserved combinations, est = −0.138 z1 + 0.333 z2 − 0.195 z3):
* **(a) rejected**: the chemistry/cycle terms are backward Euler also in the TR stage (CPL_THETA = 1, Trbdf2 docs) so their estimate is O(h²) instead of O(h³) — but with CPLTHETA = 0.5 (trapezoid also for the chemistry, test only, `c5_dB`) Δt does not rise: median 9.6e2 s (1.27e3 with 1), min 3.2 s, more Newton failures. The observed dependence of the estimate on Δt (log–log slope of |est|/|z3| for z_H in zones 45/46 against Δt: **0.88**, `ana_d.py`) is first order, but the cause is not the BE chemistry.
* **(b) confirmed in kind: a real two-zone oscillation of the accepted solution.** The stage derivative of the accepted step z3 of E_r ΔV, of the gas energy m e and of x_H⁺ in zones 45 and 46 **alternates sign from step to step** (zone 45: EV z3/y = +2.7e-2, −3.6e-2, +2.8e-2, −1.7e-2 for steps 23351–23354; 10 % of the zone's radiation energy per step later on) and the two zones are **in antiphase** (EV z3(45)·z3(46) < 0 in 72 of 74 steps; sign flips of zone 45 between consecutive steps: 48 of 73). z2 and z3 have the same sign in most steps, z1 (the previous step's z3) the opposite: the BDF-stage state itself rings, it is not a TR-stage-only artefact the filter could remove. The amplitude does not shrink with Δt (the same pattern at Δt = 2e2 and 4e3 s), so err ∝ Δt¹: the estimate sees a Δt-independent period-2 mode of size ~z. It is **not Newton noise**: CONV = 1e-3 (`c5_dC`) gives median Δt 1.39e3 s and the same antiphase (70 of 74).
* Grey (E_r, F_r as the only radiation unknowns) does not have it: the limiter there is far from the front at Δt 3e6 s. What MG adds at the front is the group closure (E_g3/E_g4 photoionisation rates of the iterate, the group's frozen Eddington factor and tie weight, the Raman/line source in the group row).
**Proposal (not implemented)**: (1) add the group unknowns' stage derivatives (`mgkeys`) to the DTERRDIAG print and check which of E_g2/E_g3/F_g3 rings with zone 45/46 (the E_r combination alone cannot say); (2) an eigenvalue test of the converged two-zone block (zones 45–46: E_g3, x_H⁺, T) for the amplification factor of the BDF stage at Δt = 1e3 s: a mode with |R(z)| ≈ 1 at the front (the photoionisation rate lags by one Newton iterate through the frozen f_g and h_g: the Jacobian is exact in the AD J·v but the group Eddington factors of the iterate are frozen, so a converged state need not be a fixed point of the true system when the true residual at CONV = 0.01 is dominated by those rows); (3) if (2) shows the mode in the exact J, the cure is in the scheme (an L-stable second stage for the group rows at the front), if only in J_b the cure is making the formal solution part of the unknowns' Newton (derivative of f_g, h_g): the Krylov solve with exact J·v already differentiates through them (`mg_eddfac_dual!`), so the first case is the likelier.

### 26.6 Runs
`/zpool/nvme/data/tabel_scratch/titan_popiii/runs/t_mgz3`: `c5_a` (first solve), `c5_z3`, `c5_z3b` (zie3), `c5_gnew`, `c5_kg`, `c5_km`, `c5_wm`, `c5_ic`…`c5_ic4` (IC), `c5_dA`, `c5_dB` (CPLTHETA 0.5), `c5_dC` (CONV 1e-3). Scripts in the agent scratchpad (`go_mgz3.sh`, `go_mgz3_ic.sh`, `chain_c5*.sh`, `ana_d.py`).

## 27. Lag audit of the group closure; the period-2 front mode; MG from the IC (branch `mgprod` from 77a9ef5; Task C6)

### 27.1 Lag audit: where every group quantity of R(y) is evaluated
Order inside one Newton iteration (TitanCore.update!): the correction is applied to the Float arrays, the `CPLH.update` hook (`mg_update!`: E_g, F_g and the grey sums E_r, F_r := Σ_g) runs, then `_ghost_and_derived!` (EOS, opacities including the group records MGVN, then `EDDFAC[]` = `mg_eddfac!`), then the residual. In the Jacobian-vector product (`adjv!`) the Duals are fed through `mg_theta!` and `mg_eddfac_dual!`. Result: **§26.5's "frozen f_g and h_g" is wrong for the residual and for J·v; they are frozen only in the band matrix J_b (the preconditioner).**

| quantity | Float64 residual (a step) | Dual residual (J·v) | lag? |
|---|---|---|---|
| f_g, h_g, tie weight, outer g_g | `mg_eddfac!` in every `update!` (VEF_ITER), from E_g, F_g, χ_g, κ_E,g, source, T of the iterate | `mg_eddfac_dual!`: the same formal solution in Duals on the iterate's arrays | none |
| grey f of the total rows | Σ f_g E_g/Σ E_g of the iterate | `M.fwt`, the same in Duals | none |
| formal-solution source (emission, Raman, H₂ fluorescence) | MGVN record, T, E_g' of the iterate | same, Duals | none |
| group opacities χ_g, κ_E,g, κ_P,g, K_1, A_1, Raman κ | MGVN of the iterate (`nlo_it`, same call as the grey means); old level MGVO (θ-mix, prescribed) | `M.gv` in the residual's number type | none |
| photoionisation / heating rates of the coupled zones | `cpl_tqg`: c u_g = q_g · c u_g(record), q_g = c(E_g − E_cmb b_g)/c u_g(record) of the iterate (`sl_qt_mg`), T_c/T_c,start, escape g, deep weight dp of the iterate; the record only normalises (q_g = 1 at the start) | same with Duals; the Jacobian cache is bypassed (`cpl_closeqg`, AD_JV) | none (but see the floor below) |
| H₂ LW absorption κ_H₂, s | `mg_h2lw!` at the iterate | same; the non-local column only inside ±3 zones in the Dual (inexact J·v, exact residual; NKCHECK passes with it, §25.2) | J·v, not a lag |
| chemistry/cycle heat cq, yq | coupled zones: `cpQ`, `cpY` of the iterate | same | none |
| RAYQ, GASQ, CQB, YQB | zero under MGROUPS in the coupled zones (`lwheat!` is off with MGON, RAYQ only from IonRay); CQB, YQB booked per step only for zones that are **not** coupled (CPLBAND) | same | lagged by design in uncoupled zones only, outside the front |
| s (scales) | `mg_scales!` at the step start | same | parametrisation |
| old-level quantities (E_g,old, slopes MGESO/MGFSO, MGVO, MGLCO) | start of the step / the TR stage | same | prescribed by the time discretisation |

Nothing in R(y) that is a function of the iterate is held. No frozen path exists to delete; no lag was removed; **the solver is unchanged by this task** (the added code is the diagnostics of 27.2 and is inactive unless `EIGSTEP` is set / adds columns to DTERRDIAG prints). Two items that are not lags but violate "no clamps, floors": (i) `MGCUFL = 1e-60` in `sl_qt_mg` and `mg_cu` (`max(c(E_g − E_cmb b_g), MGCUFL)`), which is what lets the chemistry's rates survive E_g ≤ 0 (rate below 1e-66 s⁻¹; inactive at positive fields above it); (ii) `EDD_POSITIVE` (the formal solution's `max(I, −I_b)` and the 1/3 substitute in the non-bg branch of `eddfac_dual`), an existing production clamp of the grey closure inherited by every group.

### 27.2 Diagnostics added (no behaviour change)
* `DTERRDIAG` now also prints the stage derivatives z1, z2, z3 of the group unknowns' conserved combinations `EVg` (E_g ΔV) and `QFg` (F_g inertia) for the zones of `DTERRDIAGZ` (Trbdf2.jl).
* `EIGDIAG` (NewtonKrylov.jl; `EIGSTEP=<jstep>` `EIGITER=<n>` `EIGDTS=1e3,1e4` `EIGMAX=<calls>`; default off): the exact Jacobian of the whole active system (1638 entries at 100 zones, MGROUPS=4: one Dual J·v per unit vector, `adjv!`, with the zero identity rows of the grey E_r, F_r unknowns left out, 1635 kept) at that Newton iteration for dt = EIGDTS and dt = 1e30 (J_∞ = F′, the time terms removed). With J(dt) = F′ + K/dt the backward-Euler amplification of an old-state perturbation is A = I − J(dt)⁻¹ J_∞ (K/dt = J(dt) − J_∞); z = 1 − 1/a is dt·μ of the continuous linearisation. The TR-BDF2 stage function R(z) (γ = 2 − √2) is printed too. Caveat: J_∞ also drops the advective terms that carry (y − y_old)/dt, and the branches of `decide` are replayed (frozen) as in every J·v, so the analysis is of the continuous problem on one branch assignment. EIGDIAG evaluations leave the run unchanged: `c6_dec` (without) and `c6_eig3` (with) give identical DTERR lines for jstep 23420 … 23430.
* TR-BDF2 facts used below: R(z) on the negative real axis lies in [−0.2071, 1] (minimum −(√2−1)/2 at z = −8.2), so a stiff or stable linear mode cannot sustain a period-2 oscillation; R = −1 needs an unstable continuous mode.

### 27.3 The front mode (zones 44 – 47; restart `m2c_c5_dA`, jstep 23419, 100 zones, MGROUPS=4; runs `c6_eig3`, `c6_dec`)
**(1) Which unknown rings.** `c6_dec`, 50 steps, rms over steps of z3/y_n (BDF-stage derivative over the conserved combination) and the number of sign flips between consecutive steps:

| quantity | zone 45 | zone 46 | flips (of 49) |
|---|---|---|---|
| EV2 (E_g2, optical group, carries cq+yq) | 0.27 | 0.15 | 30, 30 |
| EV1 (IR) | 0.074 | 0.039 | 32, 32 |
| EV3 (H-ionising, drives z_H) | 0.0024 | 0.0049 | 34, 34 |
| QF2 (F_g2) | 0.94 | 1.6 | 36, 34 |
| QF3 (F_g3) | 0.0063 | 0.0086 | 32, 30 |
| EV4 / QF4 (hard group, tiny energy) | 3.2 / 0.63 | 3.1 / 18 | 28 / 32, 28 / 27 |
| me (gas energy) | 0.17 | 0.059 | 32, 32 |
| x1 (z_H) | 5e-5 | 3e-4 | 32, 30 |

The antiphase of zones 45 and 46 holds for EV (49/50 steps), EV2 (49/50), EV3 (46/50), EV1 (45/50), QF2 (41/50). The ring is in the optical group 2 (energy 27 %, flux of order 1 per step) and the IR group; the H-ionising group 3 whose rate drives the front's z_H moves by 0.2 – 0.9 % per step; the ionisation unknown follows (z_H is the limiter because its error norm is relative to x_H⁺ ≈ 1e-4 – 1e-3).

**(2) The exact linearisation has no mode with amplification near −1.** `EIGDIAG` at jstep 23422 (Newton iteration 2 of the TR stage, dtime 1073 s, and of the BDF stage, dtime 537 s), for dt = 1e3 and 1e4 s, four evaluations:
| dt | state | min Re a | max |a| | modes with Re a < −0.2 | modes with |a + 1| < 0.3 |
|---|---|---|---|---|---|
| 1e3 | TR | −0.0000 | 1.0157 | 0 | 0 |
| 1e4 | TR | −0.0000 | 1.1109 | 0 | 0 |
| 1e3 | BDF | −0.0000 | 1.0136 | 0 | 0 |
| 1e4 | BDF | −0.0000 | 1.0735 | 0 | 0 |
(1635 modes each; 56 modes have |Im a| > 0.1 at dt = 1e3, TR state; all have Re a ≥ −1e-5.) The modes with the largest |a| are slow growing ionisation-front modes at zones 48/49 (E_g4 and z_H, z = dt μ = 0.0155 at 1e3: e-folding 6.5e4 s). The slowest decaying front mode is z_H, x_H₂ of zones 42 – 45 (a = 0.487, z = −1.05 at dt = 1e3). The stiff modes (a ≈ 0) sit in z_H, x_H₂ of zones 39 – 42 (chemistry). **No eigenvector among the 1635 (dt = 1e3, TR state, checked offline) has E_g2 or F_g2 of zones 44 – 47 among its three largest components**, and none alternates from zone to zone in E_g, F_g: no spatial odd–even (checkerboard) mode. By inspection of the rows this is expected: E_g sits at zone centres and F_g at interfaces (staggered), the E row uses F_g(k+1) − F_g(k) and the F row f E_g(k) − f E_g(k−1); a two-zone mode is not a null space of that pair.
So the period-2 mode is **not** a mode of the continuous linearisation at either dt, in either stage. Together with §26.5 (amplitude independent of dt; CONV 1e-3 unchanged; TR-BDF2 R ≥ −0.207 for stable modes) it is a property of the discrete, branched problem.

**(3) Branches.** `c6_dec` (SDDEC=1, SDZONES=44:47) counts how often `decide()` returns a different value at a call than at the previous one, per kind and advect id (30 + g: E_g, 40 + g: F_g), zones 44 – 47, over 50 steps: slope-limiter branch `lim:42` (F_g2) flips in zones 44 – 47 in 46 of 50 steps (184 flips), the denominator sign branch `sgn:42` in 43 of 50 (151), grey `lim:5` 48/50, `lim:32` and `lim:31` (E_g2, E_g1) 12/50 (60), `lim:44` (F_g4) 10/50; **group 3 (ids 33, 43) never flips**, as group 3 is the quiet one. The exact J·v (and J_b) differentiates one branch assignment (`FREEZE` replays the recorded decisions), so a branch flip is invisible to the linear analysis of (2) and acts as a step-to-step switch of the group-2 flux advection `advect!(frb, …, ‖ id 42)` (the `a·b ≥ 0` limiter of `advect!` is not smooth). **Conjecture, not tested**: the period-2 ring is the nonlinear switching of the limited, upwinded advection of F_g2 (and E_g1, E_g2) at the front, where the group-2 field has a local extremum between zones 45 and 46. The test that decides it needs a change of the scheme (a smooth limiter, or first-order upwind, for the group flux advection) — **not implemented; Tom decides**. A cheaper pure diagnostic would be to freeze the branch assignment of ids 41/42 from the previous step through the step (not a solution, a test).

### 27.4 MG from the initial conditions (`lines 128`, §26.4)
Why the formal solution reads E_g at all: `TitanCore.eddfac_dual`/`eddfac!` take the scattering source as S = (κ_P B + (χ − κ_P) J)/χ with J = c E/4π (EDDSCAT, VEF lagged-Λ): E_g enters **only as the scattering source**, not as a normalisation. f = K/J is a ratio of two moments of the intensities that solve a linear transfer problem with source S(E) = S_em + σ E (σ = (χ_g − κ_E,g)/χ_g · c/4π), so f is homogeneous of degree 0 in (S_em, E) jointly and a function of E/S_em only. At the first Newton iterate of the steady solve the E_g2 rows of zones 1 – 5 (E = 4.9e-19, s = 4e-7) step in the linear regime of y = asinh(E/s) to E = −8e-10 (|δy| < 0.005): the linearised root is negative because the row's E-diagonal is dominated by the (negative) compression term f E ∇·u (−5.5e-6 against absorption 9e-16 at E_old). With E < 0 the scattering term (−0.5 in units of B-source) exceeds the emission by 10 orders, S < 0 in every zone, the ray intensities are clamped to `lo = −I_b = 0` (`EDD_POSITIVE`), J = K = 0 and `fedd = max(0, min((K − 2I_b/3)/(J − 2I_b), 1))` is 0/0 = NaN. (The non-background branch of `eddfac_dual` has the substitute `fedd = 1/3` for exactly this; the `bg` branch used with VEF_BG has none.) Writing f so that it is defined for every sign of E without changing it for E > 0 is not possible without a decision about the value of the closure: (a) removing the positivity clamp for the groups makes f = K/J of a negative field (a finite ratio, with poles where J crosses zero in zones where the sign of S changes), but the clamp is also active in valid E > 0 states with steep source jumps (the reason it was introduced, `EDD_POSITIVE` docs) so the discrete solution at zie1/zie3 changes; (b) the 1/3 substitute is a floor; (c) |S| is a kink. **Nothing implemented; the options are a closure choice (Tom).** Where the MG IC solve stands: unchanged, `c5_ic4`: fails at iteration 2.

### 27.5 Gates
No solver line changed: the diff to 77a9ef5 is Trbdf2 (DTERRDIAG list, printed only for `DTERRDIAG > 0`) and NewtonKrylov (EIGDIAG, active only for `EIGSTEP > 0`). MGROUPS off: no changed line is reached. NKCHECK=2: not rerun (no lag removed, nothing to gate); zie1/zie3 windows: not rerun for the same reason; EIGDIAG inertness: `c6_dec` and `c6_eig3` have identical DTERR lines (jstep 23420 – 23430).

### 27.6 Runs
`/zpool/nvme/data/tabel_scratch/titan_popiii/runs/t_mgz3`: `c6_eig3` (EIGDIAG, 12 steps from `c5_dA`), `c6_dec` (50 steps, DTERRDIAG with the group keys, SDDEC); `c6_eig`, `c6_eig2` (first versions; EIGDIAG failed on the zero identity rows). Scripts in the agent scratchpad: `go_mgz3.sh`, `ringan.py`, `eig_an.jl`.

## 28. The Eddington factor at J = K = 0 (branch `mgprod` from 7cd05e8; Task C7, Tom's decision 23 Nov)

### 28.1 Change and gates
**Change.** At J = K = 0 the `bg` branch of the formal solution (VEF_BG: excess over the background I_b) evaluated `fedd = max(0, min((K − 2I_b/3)/(J − 2I_b), 1))` = 0/0 = NaN. The other branch has `fedd = edpos() && !(abs(xmom0) > 0 && isfinite(xmom2/xmom0)) ? 1/3 : max(0, min(xmom2/xmom0, 1))` (quoted: the condition is not "J = K = 0 exactly" but "the ratio is not finite, i.e. the denominator is zero or the quotient is non-finite", and it is gated by `EDD_POSITIVE` through `edpos()`). The `bg` branch now uses exactly that condition and value on its own ratio (denominator `xmom0 − 2I_b`, numerator `xmom2 − 2I_b/3`), at the three places that hold the formal solution: `eddfac!` (Float64), `eddfac_dual` (Dual) and `closure_sens_mt` (the Float64 sensitivity twin, `fedd` of the closure Jacobian). No threshold, no epsilon, same gate as the existing branch. `EDD_POSITIVE` (the clamp to −I_b = 0) and `MGCUFL` are not touched (out of scope; they remain the items listed in §27.1).

**Gates** (run dir `runs/t_mgz3`, cores 16–23, `a_*`; reference tree = archive of 7cd05e8 `src_7cd`, new tree `src_a1`):
1. MGROUPS off: 30 steps from `S6_auto1`: `snaps_*.jls` md5 **c29cb20d75df177176ca6d73670f78f7** in both (`a_gref`, `a_gnew`; = §25.4/§26.4).
2. NKCHECK=2, grey (`a_kg`): rows > 1e-4: 3, 2-norm 1.537e-10 (= §26.4). MG (`a_km`): rows > 1e-4: 68, > 1e-2: 3, 2-norm **2.306e-07** (= §26.4).
3. zie3, MGROUPS=4, 40 steps from `fp3a1` (`a_z3ref` = 7cd05e8, `a_z3new`): `snaps_*.jls` md5 **943ce0e62e5e5a1279b301d1b4e089d5** in both: bit-identical, so the new rule did not fire anywhere with E > 0. All 40 steps accepted, Δt 8.6e3 – 9.2e3 s (sampled DTERR lines), limiting unknown 16 (E_g4) zone 111, the Newton-failure counter constant (784) over the sampled lines; the steady solve converged in 108 iterations.
4. **MG from the IC** (`popiii_m2c.jl lines 128`, 3 steps, `a_ic3`, `a_ic3p`): **not passed, the 100-step run was not started.** The NaN of §27.4 (iteration 2) is gone: iterations 1 and 2 of the steady solve are finite (δ_W 0.72, 0.42; true residual 0.449, 0.034), but E_g2 of the inner zones then rings in sign (after iteration 2 zone 1: −2.7e-11, zone 2: +5.8e-13, zone 5: +1.0e-11 erg cm⁻³ from 4.9e-19) and at iteration 3 the residual is non-finite in 804 group rows (`NKRYLOV: non-finite J v`): "newton FAILED in 3 iterations", no step accepted, accepted steps 0, failures 0 steps (the solve stops before step 1), Δt median and limiter: none. The next 0/0 was located by a print in a scratch copy (`a_ic3r`, `src_a1d`, not committed): the **outer-boundary factor g** is non-finite, in the Float64 `eddfac!` and in `eddfac_dual`: in the `bg` branch `geddr = (−s1 + ½I_b)/(−s0 + I_b)`, in the other branch `_eddg` = s1/s0, both 0/0 when the (clamped) intensities vanish, then `max(0.5, min(·, 1))` keeps the NaN. It has no existing substitute in either branch, so no rule exists to copy; not changed (needs a decision, like the 1/3 above).
Runs: `a_z3ref`, `a_z3new`, `a_ic3`, `a_ic3p`, `a_ic3q`, `a_ic3r`, `a_gref`, `a_gnew`, `a_kg`, `a_km`; scripts in the agent scratchpad (`chain_c7a.sh`, `go_mgz3*.sh`).

## 29. Outer-boundary g at J = K = 0; census of the non-smooth switches at the zie1 front (branch `mgprod` from 9304562; Task C8, Tom's decision 24 Nov)

### 29.1 The outer-boundary g at J = K = 0
**Change.** `geddr` was 0/0 when the outgoing intensities vanish (J = K = 0), in both branches: `(−s1 + ½I_b)/(−s0 + I_b)` (VEF_BG) and `_eddg` = s1/s0. Tom's decision: g = 1/2 there, the value of an isotropic outgoing hemisphere. The guard is the form C7 used for f, with the same gate, `edpos() && !(abs(den) > 0 && isfinite(num/den))` (`_gout(num, den)`, TitanCore.jl; `edpos()` is the `EDD_POSITIVE` gate, so the grey/non-edpos behaviour is unchanged); no threshold. The clamp `max(0.5, min(g, 1))` that follows is untouched. `_eddg` now splits into `_eddg_parts` (s1, s0) and the inner-boundary `_eddg` (unchanged arithmetic, still used for `geddl`) and the outer `_eddgr` (guarded). Sites that evaluate g of the outer boundary: `eddfac!` Float64, both branches (`s!(:geddr, ...)` in the `lmax` block) and the non-`mu==2` planar branch (`k == b && s!(:geddr, _eddgr(...))`); `eddfac_dual` (Dual, both branches); `closure_sens_mt!` (the Float64 sensitivity twin, `gp`, both branches). `geddl` (inner boundary) is not changed.

**Gates** (run dir `runs/t_mgz3`, cores 16–23, `b_*`; reference tree = archive of 9304562 `src_93`, new tree `src_b1`):
1. MGROUPS off, 30 steps from `S6_auto1` (`b_gref`, `b_gnew`): `snaps_*.jls` md5 **c29cb20d75df177176ca6d73670f78f7** in both (= §26.4, §28.1). Bit-identical.
2. NKCHECK=2: grey (`b_kg`): all NKCHECK lines identical to `a_kg` (§26.4/§28.1). MG (`b_km`): AD vs FD rows > 1e-4: 68, > 1e-2: 3, 2-norm **2.306e-07** (= §28.1).
3. zie3, MGROUPS=4, 40 steps from `fp3a1` (`b_z3new`): md5 **943ce0e62e5e5a1279b301d1b4e089d5** = `a_z3new` = `a_z3ref` (bit-identical to 9304562; the guard did not fire with E > 0). (The reference run `b_z3ref` was stopped as redundant: the md5 of 9304562 is the one of `a_z3new`.)
4. **MG from the IC** (`lines 128`, 3 steps, `b_ic3`): **not passed, the 100-step run was not started.** Accepted steps 0, failures 0 steps (the steady solve stops before step 1), Δt median and limiter: none. The steady solve fails at Newton iteration 3 (δ_W 0.72, 0.42, true residual 0.449, 0.034 as in §28.1) with `NKRYLOV: non-finite J v (184 entries; first row F_g4 zone 3)`. The g of the outer boundary is finite now. The next non-finite quantity, located by prints in scratch trees (`src_b1d`, not committed, `b_ic3x`, `b_ic3d`, `b_ic3e`; every `Dual` output of the group formal solutions checked for non-finite values and partials): **the partials of the bg-branch quotients of `eddfac_dual` of the empty groups**. The values are finite and right (f = 1/3 or 1/2, h = 0, f_x = 1/3), the partials are NaN: group 4 f_x in all 100 zones, f in 82, h in 87; group 3 f, h, f_x in zones 99, 100. At group 4 zone 1: I_b = 1.59e-198, xmom0 = 3.18e-198 = 2I_b, xmom2 = 1.06e-198, d(xmom0) = d(xmom2) = 0, xmom0² = 0 (underflow), den(f) = xmom0 − 2I_b = 0 (value branch: the 1/3 substitute, partial 0); group 3 zone 99: den(f) = −3.7e-214, den² = 0. The quotient rule of the `Dual` `xmom2/xmom0` (`FX[k]`), `(xmom2 − 2I_b/3)/(xmom0 − 2I_b)` (`fedd[k]`) and `(HE + _mom1)/(xmom0 − 2I_b)` (`HE[k]`) divides (d num·den − num·d den)/den² with den² = 0: 0/0 = NaN in the partial. The guard tests the value only (`isfinite` of a `Dual` and `abs(den) > 0` look at the value), so the NaN partial passes. It is the same underflow that §23.2 handled in `mg_esurf` (units of σ). **Not fixed here** (stopped at the first site, as asked); the cure would be the quotient in units of the scale of the denominator (as `mg_esurf`), a change of the number, not of the solution.

Runs: `b_ic3`, `b_ic3x`, `b_ic3d`, `b_ic3e`, `b_kg`, `b_km`, `b_gref`, `b_gnew`, `b_z3new`; scripts in the agent scratchpad (`chain_c8a.sh`, `chain_c8c.sh`–`chain_c8f.sh`).

### 29.2 Census of the non-smooth switches at the zie1 front (diagnostic `SWDIAG=1`; no branch changed)
**Facts before** (C6, C7): no lags; no amplification −1 mode in the exact J; removing the group-advection limiter flips changed nothing; the limiting DTERR error scales as Δt^0.88.

**The branches the zone 44 – 47 rows reach** (file:line of the tree after this commit). Residual rows (`TitanResidFast.jl`): `advect!` van Leer limiter sign `decide(:sgn)` 772, limiter `a·b ≥ 0` `decide(:lim)` 773, upwind `decide(:up)` 777/783, per advected quantity (ids 1 ρ, 2 u, 3 e_r, 4 E_r, 5 F_r, 6 e_g, 7/8 x_H⁺/x_H₂, 31–34 E_g, 41–44 F_g; MGRad.jl `advect!` calls 497/498); face upwind of the momentum flux `ksflux` 684; viscosity `decide(:vis)` 1377/1379; FLUXTIE: weight `wt > 0` 1828, donor `max(h_{k−1}, 0)` / `min(h_k, 0)` 1836, SLABTIE `max(h_slab, 0)` (`st_hdonor` 736–738; 1848), frame upwind `decide(:up, 21)` 1858 and per group MGRad.jl 691, group tie 681/683/687; MLT 1595 – 1634 (`wτ > 0`, `g > 0`, hydrostatic blend `sw < 1` 1613, `|Δln P| < 1e-12`, `c_P > 0`, `∇ − ∇_ad > 0`; not evaluated here: `c.conv` is off or the zones are optically thin, `mlt_wtau>0` side 2); `excap` 740 and the structural boundary/grid branches (`P.leibc …`, `lgrid`, `GFV`/`GVAR`, `grideq_rows!` 1099 ff.: no state dependence, constant per run). Group rows (`MGRad.jl`): `mg_chif` κ_a > χ_R 88 (479), `mg_bfrac` floor MGBFLOOR 177 (479), `mg_above/mg_below` x ≥ 1 163/165, `mg_xfrac`/`mg_band` x ≥ 1 199/206, kE floor 558, f_w Σ E > 0 583, `mg_esurf` clamp 603, `mg_eofy` δ ≥ 0 367 (δ = 0 at the base state: not reached as a flip). Formal solution of every group and of the grey (`TitanCore.jl`, `eddfac!` / `eddfac_dual`): the source-slope limiter `prod ≥ 0` and its denominator sign `sm ≥ 0` (729 / 1010; it is `cvmgp`/`cvmgm`), the scattering branch of the source (717 / 995), the clamps to −I_b of the source (811 / 1021) and of the rays inward and outward (833, 863, 870 / 1046, 1075, 1082: `EDD_POSITIVE`), the f guard 1/3 and the clamps of f to [0, 1] (893, 897 / 1101, 1105), the h guard and clamp to [−1, 1] (888 / 1096), the g guard (new) and clamp (908, 911 / 1114, 1117). Material: `cplz(k)` (coupled chemistry on/off per zone) TitanResidFast.jl 211; Thomson floor of χ `max(κ_R, σ_T n_e/ρ)` PopIIIMaterial.jl 848; `chicap` 467 (off); `hotw`, `HOT`, `eqzone` branches of `material_gas0` 202 ff. (not reached: `HOT` is off, the zones are network zones); the chemistry `cpl_g` / EOS (`PopIIIMaterial.jl` 2001 – 2180) is smooth in the iterate and **not instrumented** (its cache windows `CPLJLAG`, `NLOITJ` act on the Jacobian reuse only, exact with `AD_JV`).

**Instrument.** `TitanDriver.SWON` (env `SWDIAG=1`, default off), `TitanDriver.sw(id, k, cond)` (returns `cond`, stores the side 1 = true / 2 = false at zone index k), registered ids `swreg`/`swreg_grp` (the closure switches once per group, `SWGRP[]`: 0 = grey, 1–4 = groups); `decide()` records its (kind, id) automatically; `Trbdf2.step_err!` prints after every converged stage (TR and BDF2, every attempt) one line `SWD jstep J stage tr|bdf dt DT name=sides…` with the sides of zones `SWDIAGZ` (default 43:48) of every switch evaluated since the last snapshot, then clears the store. The store holds the side at the last evaluation before the hook: the boost iteration of the converged solve evaluates the residual, the closure and the material at the converged state. The sensitivity sweeps of `closure_sens!` (perturbed states) are excluded. **Inert**: window `c5_dA`, 50 steps, MGROUPS=4 (`c8_ref` = the committed tree before the diagnostic, `c8_off` = new tree, `SWDIAG` unset, `c8_sw` = `SWDIAG=1`): `snaps_*.jls` md5 **ec6eae856249dd8517ef6f49f23e539b** in all three, the 3052 `DTERR` lines identical (timings stripped) between the three. 142 switches evaluated at zones 43 – 48.

**Result** (`c8_sw`, 50 steps, 49 consecutive pairs per stage; script `swan.py`, `swagg.py` in the agent scratchpad). Branches that never changed side at any converged stage in zones 43 – 48: all clamps and guards of the closure (source, rays in/out, f guard 1/3, f < 0, f > 1, h non-finite, h clamp, g guard) for the grey and the four groups, `mg_bfrac` floor, `mg_chif` in groups 1 – 3, kE floor, Thomson floor, `cplz` (true), MLT (`wτ = 0`), `dec:up` (all quantities, grey and groups, one side each), `dec:vis`, FLUXTIE donors (h_{k−1} > 0, h_k < 0, hd > 0 constant; the weight `wt > 0` has a front at zone 48 only), group 3 advection (ids 33, 43) and the group-3/4 tie weights. **Branches that flip** (steps, of 49, in which the side changed between consecutive steps; zones 43..48 flips):

| switch | stage | steps flipping | flips per zone 43..48 |
|---|---|---|---|
| limiter `a·b ≥ 0` of F_r advection (`dec:lim:5`) | TR / BDF2 | 47 / 38 | 24 20 10 14 13 23 (TR) |
| limiter of F_g2 advection (`dec:lim:42`) | TR / BDF2 | 46 / 40 | 18 24 10 14 13 19 (TR) |
| sign of the denominator, F_r / F_g2 (`dec:sgn:5`, `:42`) | TR / BDF2 | 46 / 36, 44 / 38 | 2 36 22 29 24 12 (TR, id 5) |
| `dec:sgn:31` (E_g1) | TR / BDF2 | 18 / 16 | zone 46 only |
| source-slope limiter of the closure, group 2 (`cl_srcslope_limiter_prod>=0@g2`) | BDF2 / TR | 13 / 7 | 0 10 8 8 0 0 (BDF2) |
| the same, group 1 / 4 / grey | BDF2 | 8 / 4 / 4 | zones 44 – 46 |
| `dec:lim:3`, `:4` (e_r, E_r), `:31`, `:32`, `:41`, `:44`, `:34` | TR / BDF2 | 4 – 12 | zones 44 – 47 |
| `mg_chif` κ_a > χ_R, group 4 | BDF2 | 4 | zone 45 |

**Phase against the zone-45/46 antiphase signal** (sign of z3/y_n of E_g2, DTERRDIAG, zone 45 and 46, 49 consecutive pairs; the signal itself changes sign between consecutive steps in 30 of 49). The correlation c = mean(side × sign) is of order ±0.7 for the F-advection branches of zone 44 (TR: `dec:sgn:42` c = +0.72 (zone-45 signal) / −0.68 (zone-46 signal), `dec:sgn:5` +0.72 / −0.76; BDF2 `dec:sgn:5` +0.76 / −0.72), ±0.4 – 0.5 at zones 45 – 47 with the opposite sign of the pair (zone 45: −0.40 / +0.44), i.e. these branches switch **in antiphase between the zone pair 45/46, in step with the ring**, but not every step (flip fraction 0.5 – 0.73 of the steps in the TR stage, 0.2 – 0.6 in BDF2); the closure source-slope limiters are weakly correlated (|c| ≤ 0.24) and flip in 8 – 13 of 49 steps. The F_g2 limiter (`dec:lim:42`) correlates with |c| ≈ 0.5 at zone 44 (TR) and 0.2 – 0.4 elsewhere.

**Jump across the strongest candidate.** The strongest is the van Leer limiter of the group-2 flux advection (and its grey shadow, F_r, whose rows are identities under MGROUPS: the same data), `qsn = cadv a b/(a + b ± ε)` for `a·b ≥ 0`, 0 otherwise. The residual is continuous across the branch (qsn → 0 at a·b = 0 from both sides): the **jump is in the first derivative**, ∂qsn/∂b = cadv a²/(a + b)² (0 on the other side), at most cadv per unit slope entering the face value with the weight ½ and the flow coefficient; a state at the kink (a·b ≈ 0) has a residual jump of 0 and a Jacobian jump of that size. This is a C⁰ kink in R(y), the structure that gives an error of order Δt^p with p < 2 near it, not an O(1) residual jump. A direct number (the residual difference with the branch forced the other way at the converged state) was **not measured**: it needs `FREEZE` replay of the other side at the converged iterate, a second diagnostic run.

**Proposed cures (Tom decides; nothing changed).** (i) The group-flux advection limiter is the dominant, antiphase switch, but C7 removed its flips and the ring remained: a smooth limiter alone is then not sufficient, and the second flipping family, **the source-slope limiter inside the group formal solutions** (`cvmgp/cvmgm`, 7 – 13 of 49 steps for groups 1, 2, 4, zones 44 – 46), has not been tested: its flips change f, h and the tie of the group rows (feedback through the closure, in the exact J as one branch assignment). The test: replace (not for production) both limiters with a C¹ one, e.g. `a b (a + b)/(a² + b² + ε')`-type smooth van Leer (Van Albada) for the advection and for `bsf`, and repeat `c6_dec`; if the limit error loses its Δt^0.88 scaling, the kink is the cause. (ii) If both are removed and the ring stays, the remaining flippers are `dec:lim:3/4` (grey e_r, E_r, 4 – 8 flips) and `mg_chif` (group 4): their effect is small.
Runs: `c8_ref`, `c8_off`, `c8_sw` (50 steps from `c5_dA`), `c8_smoke`.

## 30. Finite Dual partials of the bg-branch quotients in empty groups (branch `mgprod` from 166b04c; Task C9, Tom's decision 24 Nov)

### 30.1 Quotients in units of the denominator
**What `mg_esurf` does** (MGRad.jl): "f_x = (f E − E_b)/(E − E_b), evaluated in units of σ = max(|E|, |E_b|) (a constant of the evaluation: the same function). In Duals the quotient rule divides by (E − E_b)², which underflows to 0 for an empty group at the outer boundary (E ~ 1e-208 …)", i.e. numerator and denominator are divided by one scale before the quotient is formed.

**Change** (`TitanCore.jl`, helper `_qd(n, d)` before `_gout`). For Duals with d² a normal Float64 (d² ≥ floatmin) `_qd` returns the stock quotient `n / d` (bit for bit: partials unchanged); where d² underflows it returns the Dual built from the unchanged value q = n/d and the partials (∂n − q ∂d)/d, which never squares d (finite for d ~ 1e-198 … 1e-214). The value is `n/d` in both ranges. (First version: the scaled form everywhere; it changed the partials by round-off in every zone, so the Krylov iterates and the snapshots of the grey and zie3 gates were not bit-identical; the range selection removes that. The two forms are the same exact derivative.) Non-Dual arguments: plain `n/d`.
**Quotients converted** (every Dual quotient of the closure path with a denominator that can be empty-group small), all in `eddfac_dual`: `hx = (HE + ∫μ I)/xmom0` (HX, TIEX); `h = (HE + ∫μ I)/(xmom0 − 2I_b)` (HE, tie); `FX = xmom2/xmom0`; `fedd = (xmom2 − 2I_b/3)/(xmom0 − 2I_b)` (bg) and `xmom2/xmom0` (non-bg); the outer-boundary g in `_gout(num, den)` (both branches; `eddfac!` Float64 and `closure_sens_mt!` use it with Float64, where `_qd` is `n/d`). The guards (`abs(den) > 0 && isfinite(num/den)`) test values only and are untouched. Other quotients of the Dual closure path have O(1) denominators (χρ, ε-regularised `sm ± ε` of the source slope, μ-grid). `closure_sens_mt!` is a Float64 central-difference twin: no Duals, nothing to change.

**Gates** (run dir `runs/t_mgz3`, cores 16 – 23, tree `src_c9e`; reference `src_b2` = 166b04c):
1. MGROUPS off, 30 steps from `S6_auto1` (`e_gnew`): md5 **c29cb20d75df177176ca6d73670f78f7** (= §28.1, §29.1; bit-identical). Grey NKCHECK=2 (`e_kg`): rows > 1e-4: 3, 2-norm **1.537e-10** (= before).
2. NKCHECK=2 MG (`e_km`): rows > 1e-4: 68, > 1e-2: 3, 2-norm **2.306e-07** (not worse; identical to 3 digits).
3. zie3 MG, 40 steps from `fp3a1` (`e_z3`): md5 **943ce0e62e5e5a1279b301d1b4e089d5**, bit-identical.
4. zie1 `c5_dA`, 50 steps (`e_dA` against `c8_off`): **not identical.** The first 8 steps agree; from jstep 23427 the DTERR lines differ (snapshot md5 b6c67cb0… against ec6eae85…). Newton failures 5399 against 5402 (3 fewer), 24918 steps in both, Δt median 2.0e3 s against 1.47e3 s (min 4.2e2 / 4.4e2, max 4.0e3 / 5.2e3 s). Cause not isolated: either the window reaches the underflow range (the old partials there were NaN or inexact) or the round-off differs; a front-mode window decorrelates quickly. Gate 4 as stated is not met.
5. **MG from the IC** (`lines 128`, `e_ic3` 3 steps, `e_ic100` 100 steps). The steady solve now converges (`MGRADSOLVE: newton converged in 4 iterations, true residual 1.832e-08`), and J·v is finite everywhere. 3 steps: 3 accepted (21 Newton failures, Δt from 1.5e9 s cut to 1e-2 – 1e-4 s). 100 steps: **28 accepted, then "failure to converge after 60 attempts" at jstep 28**; Newton failures 88 (85 in the TR stage, 3 in BDF), no non-finite (`:nonfinite` 0, no `non-finite J v`), Δt median 0.11 s (min 3.2e-4 s, max 1.5e9 s is the first step), limiting unknowns 16 (13 steps; row indices as printed by DTERR) and 11 (13 steps). The failure is a Newton divergence (corrections 1e-26 – 1e-32 in the retries, dt → 1e-27), not a NaN: **no next non-finite site exists**; the group fields after the steady solve are far from a physical state (max |F_g|/(c E_g) 1e282 in group 2, sum E_g2 dV < 0). Not fixed (outside this task).
Runs: `e_gnew`, `e_kg`, `e_km`, `e_z3`, `e_dA`, `e_ic3`, `e_ic100` (and the first-version runs `d_*`). Scripts in the agent scratchpad: `chain_c9a.sh` – `chain_c9g.sh`.

## 31. Audit of the photo-heating terms of the gas energy: nothing is missing in the supported configuration (branch `gasheat` from 063452c; Task GH, Tom's decision 24 Nov)

**Question** (H2D diagnosis of zie3, `h2diag/out/`): the network has H⁻ photodetachment and photoionisation rates; is their energy (hν − threshold per event) missing from the gas energy row? **Answer: no. No solver code was changed** (a first implementation, kept as a patch in the agent scratchpad, was withdrawn: it fixed a path that no supported run takes, see the SLH row). The tree differs from 063452c by `julia/photoheat_check.jl` and this section, so every gate (MGROUPS off bit-identical, NKCHECK=2 grey and MG, the zie1/zie3 windows, zie3 MG from `fp3a1`) is the 063452c result unchanged; no window was rerun.

### 31.1 Audit (supported stack, `popiii_stack.jl`: SL3=1, LOCALJ=1, NLOPAC=1, NLOPACJ=1, G2OPAC=2, SLIMP=2, COUPLED; line numbers at 063452c)
| process | rate: where, which field | energy to the gas row | same photons leave the radiation |
|---|---|---|---|
| H⁻ + γ → H + e | the network's photo list (`ph3`, PopIIIMaterial.jl:1610; `kHm` of the `extra` is zeroed under LOCALJ, :1594), J = J_cmb + W B_ν(T_c) of the zone's star-light record (grey), group fields (MG) | grey: in the exchange `c κ_E E_r − 4π κ_P B` (TitanResidFast.jl:1684; MG: `Mg.xch`). κ_E (G2 `means`, G2Opacity.jl) holds H⁻ bound–free with the network's n_H⁻ and, under NLOPACJ, the weight B_ν(T_c) (PopIIIMaterial.jl:389, :590): **the field of the rate**. EOS holds the binding energy (ChemNet.jl:145, E0 = −(χ_H + 0.754 eV)), so the thermal gain is hν − 0.754 eV per event | the same term (−κ_E c E_r in the radiation row; MG: group rows) |
| He, He⁺ + γ | same list and field | κ_E: He I ground and He II levels bound–free (G2Opacity.jl `ahe`), network n_He, n_He⁺, n_He²⁺ (:573, :602) | same |
| H(n = 2…) + γ | three-level atom: P12, β of the record (`tl3_heat`, :1197) | `chemq`, `cycq` through the cooling closure (`cpL`, TitanResidFast.jl:1727) and `cpY`; H bound–free is left out of κ_E in case-B zones (`hbfP` false) so nothing is counted twice | `cqheat`, `yqheat` in the radiation rows (:1678, :1703, :1784) |
| H(1s) + γ (`kH`) | `STARLIGHT.pH`, **nothing unless SLH=1**; SLH=1 is an error with SL3=1 (popiii_m2c.jl:497) | not applicable (zero in every supported run: `SDLAG` prints kH = 0 in all zones of zie3) | not applicable |
| H(1s) + γ, MG | `mg_kion` / `mg_h1s_reactions` (MGOpac.jl:240, :261), photon-conserving pair | the group rows' absorption `c E_g n_1 S1/SB` with ε̄_g, §18 | same rows |
| LW H₂ + γ | `kLW` (grey, `lwheat!` :1603); MG `mg_h2lw!` (MGOpac.jl:332) | grey: GASQ, (4.48 + 0.4) eV per dissociation, lagged one step (7e-10 erg g⁻¹ s⁻¹ at zie3 log r 2.61, table 3 of H2D, against 1e5 for the exchange); MG: κg of the LW group, in the iterate | grey: GASQ in the radiation row; MG: κ_H₂ of the group |
| Li + γ | photo list | **not in κ_E, no energy term** | no term |
| H₂⁺ + γ | **not in the network** (ChemRates.jl:98: "its inverse is H₂⁺ photodissociation, needs σ(ν): one-way for now") | none | none |

### 31.2 Numbers (`julia/photoheat_check.jl`, run with `G2OPAC=2`)
* **H⁻: the rate's energy and κ_E's are the same integral.** For J = W B_ν(T_c) (zie3 photosphere zones: T 4094 – 5205 K, T_c 5851 – 5916 K, W 0.23 – 0.60, plus T = T_c = 10332 K, W = 1 and a cold case) the network's rate R = 9.26e5, 1.65e6, 5.96e5 s⁻¹ per H⁻ (as `kHm` of the zie3 `SDLAG` print) and the energy 4π∫σ_H⁻ J (1 − e^{−hν/kT}) dν per H⁻ agree with the absorbed power of κ_E (H⁻ bound–free alone, T_w = T_c) ρ κ_E c E_star, c E_star = 4σ W T_c⁴, to **1.00000** (0.99997 at 10332 K: quadrature). Mean photon energy ⟨hν⟩ = 1.71 eV (1.59 – 2.27 eV), i.e. a thermal gain of 0.83 – 1.51 eV per event is already in the row. Adding Γ = Σ rate × ⟨hν − E_th⟩ to the gas row would count it twice.
* **Li**: at photo-ionisation equilibrium (Li⁰ share 4e-8 – 3e-7) the power is **1.7e-10 – 1.6e-9** of the H⁻ power (x_H⁻ = 1e-9): a real but negligible gap, not closed (it would need the energy integral through every photo-rate path: static table, LOCALJ table, group tables).
* Closure caveat that is not a missing term: the rate (R, species rows) and the energy come from one J only with NLOPACJ on (zones with a three-level record); in a zone without one the energy is weighted with B_ν(T) of the gas and the rate with the static field.

### 31.3 What was tried and withdrawn
`ChemNet.photoenergy` (the rate's integral with the extra factor hν, same nodes) and a source `hE` per neutral H in `tl3_heat` for `kH` (cq → gas through `cpL`, → radiation through `cqheat`; q-scaled in `cpl_tq`), the one photo-process whose energy is missing. It is exact and inert at SLH=0, but SLH=1 cannot be combined with SL3=1 (error) and the supported runs have kH = 0, so it was dropped rather than shipped untested. The non-three-level `starlight_terms` path (SLH=1, no `tl3_heat`) still has no photoionisation energy: the STARLIGHT docstring says so.

### 31.4 Open items this audit found (not changed)
(1) Li photoionisation energy (≤ 2e-9 of H⁻). (2) H₂⁺ photodissociation is not in the network. (3) The grey LW heat is lagged one step (GASQ); negligible at zie3 (7e-10 against 1e5 erg g⁻¹ s⁻¹ in the infall), exact in MG.

## 32. The initial group state from one implicit-Euler radiation step (branch `mgstart` from 063452c; Task C10, Tom's decision 24 Nov)

### 32.1 Change
`popiii_m2c.mg_radsolve!` no longer solves the group rows at Δt → ∞ (`TX.MGSTEADY`, deleted). It takes **one implicit-Euler step of the same rows at the held gas state with a finite Δt_0**: the E_g time term, the flux inertia and the grid term of the tie use Δt_0 (`MGRad.mg_rows!`: `dts = MGDT0[] > 0 ? MGDT0[] : dt`, `MGDT0` is set only inside the solve); the old level is the c8bc41b split, which is also the Newton initial guess; θ = 1; rows, residual, restricted band Jacobian and the exact AD J·v are unchanged. **Δt_0 = t_lc = R_out/c** (R_out = the outer interface radius, 2.32e9 s for the three states) when this section was written; **since §41 Δt_0 = 100 t_lc, and the `MGRSDT` switch (`tlc` | `100tlc` | `dt`, diagnostics only) is deleted.** Everything else that uses the step's `dt` (excap, ṁ from x_me − x_me,old, cq + yq, RAYQ, GASQ) is as in §26.
**Iteration cap**: 1000 (`MGRSNITER`, the C5 cap, unchanged; the solve sets it). The "niter 25" in the `MGRADSOLVE: start` line is the restart's own value printed before the solve; it was never the cap (the report now also prints the cap). **True-residual report**: it printed `Trbdf2.TRLAST`, which is set only on convergence (hence 0.000e+00 on a failure); it now prints `TRUERES[][1]`, max |R|/(largest J_b entry) at the last iterate.
**What ends a failed solve** (new `Trbdf2.NEWTONERR`, the text of the exception `newton0!` swallows, printed in the final error): not the cap and not a divergence test but **`LAPACKException` from `gbtrf!` (the band LU in `JuliaSolver.matslv!`): an exactly zero pivot**. With `MGPIV=1` (`s_cpiv_z9`): "zero pivot at unknown 5134: equation 17, zone 300 (block 302 of 302)", with 0 non-finite matrix or right-hand-side entries: the last block, the outer ghost zone, F_g4 row (unknown 17; 5132 = equation 15, F_g3, in the other two failures). The iterates before it are already far off: iteration 1 has |δ|_W 1e23 and a true residual 1.4e4 (E_g2 row, zone 252), from iteration 2 the F_g3 rows of zones 259–274 stay at 1e19–1e21 (trust region, no progress) and iteration 22 meets the singular band. The earlier failures (19 iterations at FLUXTIE 0.1,1; 197 at FLUXTIE 0,0 in `zie3mgnt`) have 18 resp. 198 Newton linear solves in their log, i.e. also an exception at the last iteration; I did not rerun the old binary, so that they are the same exception is inferred, not shown.

### 32.2 States (Δt_0 = t_lc unless stated, the value of that time; since §41 the code uses 100 t_lc; ΣE_g − E_r(grey) relative to E_r(grey))
| state | converged (iterations) | ΣE_g − E_r | min E_g per group | max \|F_g\|/(c E_g) (mean of two zones; larger-zone) |
|---|---|---|---|---|
| (i) IC | yes (3), true res 1.3e-3 | −3.8e49 erg (−5.1e-3) | groups 3, 4 are 1e-230 or smaller in the outer zones (sums 6e5, 1.6e-5 erg; split 2.2e6, 6e-5) | 1.5e229 (group 3, interface 97); 0.21 with the larger zone; group 2 0.23, group 1 2e-6 |
| (ii) zie1 `S6_auto1` | yes (55), 8e-6 | +2.3e48 (+2.6e-4); (the Δt → ∞ solve: −1.0e49, −1.1e-3) | 1e-211-fold changes against the split in group 3 outer zones (empty) | 1.06 (group 3, interface 100); 0.79 |
| (iii) zie3 `fp3a1` | yes (108), 6.3e-3 | +2.7e45 (+3.6e-7); (Δt → ∞: +1.36e51, +18 %) | group 3 outer zones 1e-190 relative | 1.04 (group 2, interface 298); 0.92 |
| (iv) zie3 `z19zie3S9` | **no**: zero pivot at iteration 22 (FLUXTIE 0.1,1) and 16 (FLUXTIE 0,0, equation 15) | | | true residual 3e19 (resp. 1.6e16) at the last iterate |
Diagnostics (1 step each): **Δt_0 = first dt**: IC 3 it, −2.9e49 (−3.9e-3), F/cE 1.8e229; zie1 5 it, +3.0e45 (+3.4e-7), 1.57 (>1: causality violated; groups 2, 3); fp3a1 7 it, +2.5e40 (3e-12), 1.74; **S9 converged in 6 iterations** (dt_0 = 1.65e5 s), ΣE_g − E_r +5e42 (7e-10), F/cE 1.75 (group 3, interface 298, mean of two zones; 0.92 with the larger zone). **Δt_0 = 100 t_lc**: IC 3 it, −8.5e49 (−1.1e-2), F/cE 4e277; zie1 56 it, +4.5e48 (5e-4), 0.99; fp3a1 108 it, +2.6e46 (3.5e-6), 1.00; **S9 fails** (29 iterations, zero pivot, equation 15). So **t_lc fails a gate (S9 converges) that Δt_0 = the first dt passes**; I did not switch the criterion (Tom decides). The cost is a >1 causal violation of |F_g|/(c E_g) at the small Δt_0 (1.5–1.7 in groups 2–3 in the interior zones where it is largest, against 0.9–1.06 at t_lc). The huge IC ratios are empty groups (E_g ~ 1e-230, F_g not underflowed): the ratio is not a physical measure there.

### 32.3 Gates and runs (`runs/t_mgz3`, cores 16–23, tree `src_s1`, names `s_c*`)
* MGROUPS off, 30 steps from `S6_auto1` (`s_cgnew`): md5 **c29cb20d75df177176ca6d73670f78f7** (bit-identical to 063452c). NKCHECK=2 grey (`s_ckg`): identical to C9's numbers (eps ×0.01: 2-norm 8.261e-10, rows > 1e-4: 41, > 1e-2: 2). NKCHECK=2 MG (`s_ckm`): 2-norm **2.282e-07** (C9 `e_km` 2.276e-07; gate 2.306e-07), rows > 1e-4: 225, > 1e-2: 64 (e_km 225, 63).
* **IC** (`lines 128`, `s_cic3`, `s_cic100`): **step 1 is not accepted, 0 accepted steps** (60 attempts, Δt 1.5e9 → 1e-27 s), 3 and 100 steps alike. C9's steady solve had 3 accepted (28 of 100). The solved state is no better: groups 2–4 changed by up to 1e125 against the split.
* **zie3 `fp3a1`, 40 steps** (`s_cz3`): 40 accepted, 0 Newton failures (fail counter 784 before and after), sampled Δt 9.0e3 and 1.06e4 s (steady solve `e_z3`: 9.2e3, 8.6e3), limiter E_g4 zone 111 (unknown 16), as before; snapshot md5 e1355aca… (differs from `e_z3` 943ce0e6…: the initial state changed: group 2 is now 3.1e43 → 2.8e45 erg instead of 4.5e45, E_r unchanged to 3.6e-7 instead of +18 %).
* **zie3 S9**, 40 steps with FLUXTIE=0.1,1 (`s_cz9a`) and 0,0 (`s_cz9b`): neither starts (see 32.1).
* **zie1 `c5_dA`, 50 steps** (`s_cdA`): this checkpoint carries group fields, so **no solve runs and the run is bit-for-bit `e_dA`** (50 accepted, 1 failure, Δt median 2.0e3, min 4.2e2, max 4.0e3 s, limiter z_H zones 45/46). The brief's comparison for the initial state therefore needs `S6_auto1`: **`s_cz1`, 50 steps from `S6_auto1`**: 50 accepted, 3 Newton failures, Δt median **5.6e2 s** (min 4.5e-2, max 6.8e3), the first steps at 4.5e-2 s growing to 3e3 s within 20 steps, limiter x_H2 zones 53–59 early, then z_H zone 45. The earlier steady solve (`c5_wm`, §26): first sampled Δt 7.7 s, median 1.3e3 s over 300 steps. The new initial state starts the ramp three orders lower (4.5e-2 against 7.7 s); only 50 steps were run, so the long-term Δt is not compared.
* Diagnostic runs: `s_cvdt_*`, `s_cv100tlc_*` (1 step each), `s_cpiv_z9` (`MGPIV=1`).

## 33. The zero pivot in the outer ghost block of the radiation solve (diagnostic only; branch `mgstart` from 3f92836; Task C13)

No numerics changed. Inert diagnostics, all off by default: `MGC13DIR=<dir>` (+ `MGC13CK=<iterations>`) dumps, at every `matslv!` of the initial radiation solve, the band J_b, the residual and the group state (`TD.DIAGHOOK`, `NewtonKrylov.mgc13_hook!`; at the `MGC13CK` iterations also AD and central-FD J·v for 24 unit vectors and the residual of the band step under J_b and under the exact J); `TitanCore.QDHITS` counts the underflow branch of `_qd` while `MGC13DIR` is set. With the variables unset the S9 solve is C10's trajectory (`s9c`: 22 iterations, zero pivot at 5134). Run dir `runs/t_mgc13` (cores 16–23, 24–31); dumps `d9` (S9, FLUXTIE 0.1,1; the failing solve with the dumps stops at iteration 18, `d9b` at 15: the J·v checks perturb the trajectory), listings of every nonzero of the F_g3/F_g4 rows and columns of zones 255–300 `an/jb_F3F4_cloud_it{1,18}.txt`, analysis scripts in the agent scratchpad (`c13/an*.jl`).

**Q1, structural or numerical: numerical, cond(J_b) ≳ 1e26.** At S9 iteration 18 the double LU gives an exact 0.0 at unknown 5132 = F_g3 of the ghost block (zone 300; 5134 = F_g4 in the original run, the same mechanism). The same band matrix factorised with 400-bit arithmetic (banded LU, same row scaling, same pivoting) gives |U| = **7.0e-27** there (iteration 1: 2.1e-25, the 1e-25 values of `MGPIV`), against ≥ 1e-9 for every other pivot: not structural. There is no empty row or column: the ghost row is F(300) − F(299) (scaled ±1, nom 5.03e-37 both) and the boundary row (zone 299) is F(299) − c g E(298) with g = 1.0 (group 3) and 0.5003 (group 4); `_qd` is on the stock-quotient branch (0 underflow hits in all 18 iterations); the CMB weight is the floor b_g(T_cmb) = 1e-200 (groups 3, 4; group 2: 9.7e-65), ξ·b·c = 1e-198 against s_3 = 1.7e-44. The null vector of the double LU (|A x|/|x| = 1.5e-22) is purely F_g3 (E_g3 = 2.9e-6 F_g3 by the boundary row, F_g4 = 0): F_g3 = 1 (zone 299, 300), 0.13 (298), 4.4e-2 (296), 8.5e4 at zone 273, then **falling inward to 1e-18 at zone 200 and 1e-192 at zone 100**: the free-streaming beam F ≈ c E_{k−1} (the upwind tie) of the empty, optically thin group 3 in zones 250 – 300, with the outflow boundary row F = c g E identical to the tie, so the outer boundary does not constrain it, and the opaque interior kills it. Pivots of the F_g3 columns are 2e-9 – 1e-8 (row-max scaling gives the E_g3 rows an E_g2 entry as their largest, ∂R_E3/∂y_E2 = 6e3 against 0.64 for the own unknown, zone 273); the chain of row exchanges ends with F2@z198 (label of the original row) as the pivot row of the last column.
**Accuracy of the band solve (400-bit reference, iterations 1 – 18): row-max scaling as in the code: worst per-group relative error 5.6e-8 (it. 2), 3.5e-2 (3), 7.4e-2 (9), 3.3e-1 (15), 32 (17), 66 (18) and the zero pivot; Ruiz two-sided scaling (10 sweeps, max norm) before the same pivoted LU: ≤ 4e-13 at every iteration (also without pivoting).** The linear solve itself is correct to rounding only with the two-sided scaling.
**Q2, exact J·v:** J_b agrees with the AD J·v, entry for entry, in the band: max relative difference 1e-8 (F_g, E_g3, E_g4 columns) and 3e-5 – 7e-5 (E_g2 columns, zones 255 and 270); out-of-band AD entries are ≤ 1e-12 of the column maximum. Central FD (ε = 1e-5) agrees for the F columns (1e-6) and not for the E columns of empty groups (truncation of the sinh variable: reported only). The residual of the band step under the exact J equals the one under J_b (F_g3 rows 8.8e6 against 9.7e6, E_g2 7.4e4 against 7.4e4, scaled; the 1.4e4 start residual is the E_g2 rows of zones 251 – 271): **the exact J has the same near-zero**; GMRES does not meet it because it minimises in the W norm, in which F_g of an empty group has weight ~1e-40.
**Q3, the F_g3 residuals of zones 259 – 274:** at iteration 1 they are small (|R_F3| ≤ 1e-23 absolute; the first step is accepted by `dmax`, true residual 1.4e4 in the E_g2 row of zone 252). The reference solution of the linear system at iteration 1 has F_g3 corrections up to **1.4e24 nom** (zone 273; 5e24 at iteration 3), i.e. ΔF = 1e-15 – 1e-14 against c E_g3 = 1e-62 – 1e-51; `boxclip!` clips only the E_g unknowns (codes 8), `mg_dmax!` and `stepsize` see F_g only through the weight nom/max(|F|, ffl c E_r(grey), …) ≈ 1e-40, so the step (|δ|_W 3e-18 at iteration 1) is invisible and the globaliser scales the whole vector by λ = 0.125: iteration 3 starts with F_g3 = 2e-16 at zone 273 against c E_g3 = 5e-37 (20 orders of causality violation), E_g3 = s/2, residual R_F3 = 3.6e11 absolute, 1e19 – 1e21 scaled. Source of the E_g3 / E_g2 stiffness: `MGROW` (`s9c`, zone 273, first evaluation): the E_g3 row residual is entirely the group transfer, xfer = +2167.7 erg/s (E_g2 row: −2167.7), time 0, div 9e-175, absorb 1.6e-175; the balance E_eq = 2167.7/(c κ ρ dvol) = 1.3e-40 over the time Δt_0 = 2.3e9 s is 4e3 times the scale s_3 = 3.5e-47, which `mg_scales!` forms with the run's first Δt = 1.65e5 s (1/(c ρ Δt), `TF dtime`) and not with the Δt_0 of the rows (`MGDT0`, 1.4e4 times larger). The split initial guess has E_g3 = 1e-61 … −8e-60 (negative at zones 254 – 257) against the old level 1e-208; the CMB term (1e-200) plays no role.
**Q4, IC** (`lines 128`, `ic3`, the production env of zie1, `MAXSTEPS=2`): the solve converges in 3 iterations (true residual 1.287e-3 = C10) and **step 1 is accepted** (Δt 1.544e9 s, TR stage 1 iteration); the failing step is **step 2** (`DTERR statistics: steps 1, fail_tr 60` in C10, `jstep 1`; §32.3 "0 accepted steps" should read 1 accepted, step 2 fails). Newton of step 2 (TR stage, Δt 9.04e8 s): true residual **0.357 in the E_g4 row (equation 16), zone 52 at iteration 1, zone 99 afterwards, unchanged to 1e-11 over 25 iterations**; the step is set by F_g1 at interface 11 (|δ|_W 1e-21 × weight 3.8e28 → 1e7 – 1e8; λ = 3e-10 – 1e-6). Scale there: s_g4 = 2.5e-62 (zone 52), 2.0e-63 (zone 99); E_g4 = 6.7e-208 (zone 52), 8.8e-66 (zone 99); `nom` 7.6e-55, 5.8e-56; J_b own entries (E row) 6.5e-29, 2.4e-14.
**Q5, cause and cures** (not implemented; Tom decides). Cause: in the empty, optically thin groups 3 and 4 the radiation rows of the outer zones form a one-directional (upwind) transport chain whose outer boundary row is the same condition as the tie, so J_b has a near-null F_g mode (cond 1e26) that the row-max-equilibrated double band LU cannot resolve (exact zero pivot at the last block, errors of order 1–60 before it); the exact Newton step is itself huge along that mode (1e24 nom) and F_g steps are neither boxed nor seen by the weights. (a) **Two-sided (Ruiz) equilibration of the band matrix in `matslv!` and `bandlu`** — same equations, same solution; removes the zero pivot and gives 1e-13 accuracy at all 18 iterations (the sole cure that leaves every residual and Jacobian untouched). (b) The F_g unknowns of the trust region and of `mg_dmax!` measured in the same units as y_g (|δF/nom| ≤ box, as the E_g rows; it changes the globalisation, not the equations: a limiter in Tom's terminology). (c) `mg_scales!` with Δt_0 inside the initial solve (the scale is a bijection parameter; it removes the 4e3 mismatch of E_g3 but not the near-null mode). Recommended order: (a), then re-measure; (b) only if the F step still dominates.

## 35. Ruiz equilibration of the band LU; `mg_scales!` at the start-up Δt_0 (branch `ruiz` = popiii-proto cdaf476 + `mgstart` c76b6c0; Task C14, Tom's decision 24 Nov)

Merge note: `mgstart` branched from 063452c, before popiii-proto split `popiii_m2c.jl` into `PopIIIRun.jl` + `popiii_run_body.jl`; the merge took the proto side of `popiii_m2c.jl` and applied mgstart's diff of `mg_radsolve!` to `PopIIIRun.jl` (commit 22f3996). **That base runs with TDC (neqn 18 for MG), the mgstart tests of §32/§33 did not (neqn 17)**: every comparison below that says "ref" is 22f3996, not the §32 numbers.

### 35.1 Changes (two commits)
**(1) Ruiz two-sided equilibration** `BlockSolver.ruiz!(dr, dc, E, neqn, k0, nb; sweeps = 10, tol = 1e-3)`: the band matrix J_b is replaced by D_r J_b D_c, every row and column max-norm in [1 − 1e-3, 1 + 1e-3] or after 10 sweeps (each sweep divides the scales by the square roots of the max-norms of the scaled rows and columns; an empty row or column keeps 1, a non-finite entry is left out of the norms). The system J_b x = b is solved as (D_r J_b D_c) y = D_r b, x = D_c y: same equations, same solution, only the rounding and the pivots change. It is the one scaling of **every** factorization of J_b, grey and MG, with no switch: `BlockSolver.Penta` (the grey solver; the cached LU of `REUSE_LU` keeps D_r, D_c), `JuliaSolver.matslv!` (MG) and `NewtonKrylov.bandlu` (the preconditioner; `Sys` carries `dr`, `dc`). The row-max scaling of the factorizations is deleted. `Sys.sc` stays as 1/max|row of J_b| and is only the *measure* of the true residual (`trueres`, "max |R|/largest J_b entry of the row", the convergence test) and of the diagnostics: the test is unchanged. Not touched: the pairs solver `BlockSolver.matslv!`/`_solve!` (used only by `solver_check.jl`, row-max scaling kept there).
**(2) `mg_scales!` at the start-up step's own Δt_0**: the time term 1/(c ρ Δt) of the zone sink in `mg_scales!` uses `MGDT0` (set only inside `mg_radsolve!`) instead of the run's first dt; `mg_radsolve!` sets Δt_0 = t_lc = 2.3e9 s before its `mg_predicted!` (and clears it on an exception). The scales then match the rows of the step they serve (E_eq/s_3 ≈ 4e3 at S9 with the first dt). `mg_advscale!` keeps the real dt (the rows' ṁ is the step's). s stays a parametrisation (bijection y ↔ E for every s > 0).

### 35.2 The band solve against 400-bit arithmetic (`runs/t_ruiz/dump9`, `an/an_c1_18.out`; script `anruiz.jl`)
S9 start-up solve under commit 1 (Ruiz, scales still at the first dt; `MGC13DIR` dumps, no J·v checks, so this is the unperturbed trajectory; 130 iterations). `ruiz!` is extracted from the tree; the code path (scaled band, `gbtrf!`/`gbtrs!`, x = D_c y) against a 400-bit banded LU of the same system, iterations 1 – 18: **worst per-group relative error (max-norm, groups 1..4) 8.8e-14** (it. 10, group 1; all other group maxima ≤ 6e-14, most ≤ 1e-14); row-max scaling in §33: 5.6e-8, 3.5e-2, 7.4e-2, 3.3e-1, 32, 66 and the zero pivot. All 10 sweeps are used at every iteration (the 1e-3 test is not met by this matrix). The non-radiation unknowns of the restricted system (unknown 18 and the gas rows; their solution is ≈ 0) show 1e-10 – 1e-9 relative to their own maximum, i.e. ≤ 4e-43 of |x|max of the whole vector.

### 35.3 States (MG; `runs/t_ruiz`; include path unless noted; ref = 22f3996 = cdaf476 + mgstart, with TDC)
| state | start-up solve (Δt_0 = t_lc at the time; §41: 100 t_lc) | steps |
|---|---|---|
| zie3 `z19zie3S9`, FLUXTIE 0.1,1 | §32: zero pivot at iteration 22. **c1 (Ruiz only): converged, 130 it, true res 6.0e-4.** **c2 (+ scales at Δt_0): 6 it, 7.2e-6** (ΣE_g − E_r +9.04e-6 of E_r; F/cE 1.034, group 3 interface 298) | 40 accepted (c1 and c2 alike), DTERR counters identical in c1 and c2; c2: 9 TR-stage failures, Δt median 6.3e4 s (min 1.5e4, max 1.5e5), dt limiter T@124 (24), ρ@118 (11); group limiter E_g4 (unknown 16) in 40/40; max F/cE per group 0.997 / 1.04 / 1.03 / 0.012 (larger zone: 0.92 / 0.92 / 0.92 / 0.009), E_g > 0 everywhere |
| zie3 S9, FLUXTIE 0,0 (c2) | **converged, 7 it** (§32: zero pivot at 16), F/cE 2.09 (group 1, interface 172) | 40 accepted, 4 TR-stage failures, Δt median 4.1e4 s (min 1.8e3, max 1.3e5), limiter T@122 (37); **E_g1 < 0 in 31 zones at the start (min −0.01) growing to 87 zones (min −0.07 erg cm⁻³, zones 124 – 210) at step 40: F/cE of group 1 is then undefined (1e299 by the code's own definition, up to 14 – 100 with a mean of two zones)**: with the flux tie off the group-1 field leaves the positive cone (E_g = s sinh y is free in sign) |
| IC (`lines 128`, zie1 env) | 3 it, true res 9.3e-4 (ref: 1.29e-3) | **3 steps: all accepted, 0 failures** (Δt 1.5e9, 2.6e9, 3.3e9 s; limiter m@2, T@100). 100 steps: **12 steps accepted, the first 4 at full Δt (1.5e9 – 4.1e9 s), then Δt collapses (step 5: 4e7, 6: 39 s, 12: 0.4 s; 16 TR-stage failures and 1 BDF failure by step 12) and the run stops at step 13 with `DomainError` in `_tdc!`** (35.5). ref: no step completes (step 1 fails in its second stage with a DomainError and the run stops) |
| zie1 `S6_auto1`, 50 steps | **c2: not converged in 1001 iterations (1481 s)** (c1, `MGRSNITER` default: not converged in 893 iterations, stopped; c2 with a 150 cap: dmax 3e9 at 151 it, true residual 4e-12). **ref: not converged either (247 iterations seen, dmax 1e11 – 1e14, then stopped)**; C10 (no TDC, neqn 17): 55 iterations | no step run (the start-up error stops the run) |
| zie3 `fp3a1`, 40 steps | **c2: 14 it, 2.2e-7** (C10: 108 it, 6.3e-3) | 40 accepted, **3** Newton failures (counter 784 → 787; C10: 0), Δt median **8.7e3 s** (min 3.5e3, max 2.0e4; C10 sampled 9.0e3, 1.06e4), dt limiter T@111 (20), E_r@110 (18); group limiter E_g4 (unknown 16) 36 of 40 |

### 35.4 Gates (`scripts/dev/gates.sh --nodes 2,3 --only 1,3,4,5`, trees `git archive` of c2 = 20377b5 and of ref = 22f3996, TitanStack images, proto mode; `runs/t_ruiz/gates_out/summary.txt`)
* **Gate 1, NKCHECK=2 (zie1 S6_auto1, 5 steps, eps ×1, 2-norm rel)**: grey **c2 3.050e-10, ref 2.988e-10 (+2 %)**; the documented 1.5e-10 of the table is stale at this base (the table FAILs against it, +103 %: it is the TDC base, not the change). MG: **no value in either tree**, the start-up solve of S6_auto1 does not converge (35.3), so NKCHECK is never reached (c2: 1001 iterations, 1545 s).
* **Gate 2** (bit identity) not run, fails by design (the iterates change).
* **Gate 3** (zie1 S16 and zie3 S8, 50 steps, grey): both complete 50 steps; not identical to ref by design. Counters at the end of the window, c2 / ref: S16 steps 64883 / 64884, `fail_newton` 17469 / 17469, `rej_err` 250 / 250, repeats 1499 / 1500; S8 identical to the last counter (steps 32050, `fail_newton` 3892, `rej_err` 55). Wall (shared box, load 25 – 70): S16 2073 s / 2043 s, S8 1028 s / 1095 s.
* **Gate 4** (ETOTMON ledger imb/thr): S8 1.179e-3 / 1.179e-3 PASS; **S16 1.342e-3 / 1.090e-3 (+23 %) FAIL by the 1.05 rule** (both far below the 1e-2 absolute bound; the S16 window is the dt collapse at Δt ≈ 30 s, where 50 steps are 50 different iterate histories).
* **Gate 5** (zie3 `fp3a1`, 40 steps, MGROUPS=4, **proto mode**): **no result: the start-up solve had not finished after 1 h 34 min (single thread busy, killed by me)**. The same state in the production-env mode of C10 (`ref` mode, `c2_z3`) passes: 14 iterations, 40 accepted, Δt median 8.7e3 s (≥ 0.8 · 9e3). A proto-mode run of ref with a 300-iteration cap (`ref_mgz3p`) had no result after 3 h 10 min either (killed), so the slow proto-mode start-up is not caused by this change; it is not understood (the same state in the production env converges in 14 iterations).
* **Converged solutions at fixed Δt** (grey; `SDFIXDT`, CONV 1e-8, DTERR 1e-5, `NKRYLOV=1,1e-8,60`, 2 steps, c2 against ref): zie1 S16 (Δt = 20 s), last snapshot: r 0, ρ 1.4e-15, m 1e-15, T 7.2e-10, E_r 2.0e-12, e 2.7e-11, x_H+ 1.5e-11, x_H₂ 9.8e-11, e⁻ 6.7e-11 (pointwise relative; the trace species He, Li, H⁻ 8e-6 – 2e-5 of abundances ≤ 4e-12); u 5e-6 pointwise (1e-11 of max|u|), F_r 2.7e-8 pointwise (1.3e-13 of max); zie3 S8 (Δt = 1e4 s, 298 zones, `SDSTATE` 9 digits): T 5.1e-10, E_r 2.8e-10, ρ, x_H+, x_H₂, r equal to the 9 printed digits, u 8e-7, F_r 1e-4 pointwise at 6 printed digits. As in LG's check, the converged solution is the same; only the iterates differ.

### 35.5 Failures that remain: row, zone, cause (not implemented; Tom decides)
**(a) S6_auto1 start-up (zie1, TDC base): not converged in ref and in c1/c2, so not caused by this change. Cause: the TDC unknown.** With `NWTRACE` (`c2_z1d.nwt`, 150-iteration cap): from iteration 3 on the true residual is 4e-12, |δ|_W 3e-10 (converged by every measure of the Krylov step) while `dmax` stays at 3e9 – 4e9 and the iteration counts never end. The per-equation list of the trace shows where it comes from: **equation 18, the turbulent velocity w, zone 2, raw correction −2.8e19** (all group equations 10 – 17: 0.0). `MGRad.mg_restrict_band!` (MGRad.jl:777 – 786) turns the rows and columns 1 … `MGI0` into the identity with zero right-hand side; with TDC the last unknown (w, 18) is outside that range, keeps its row, and its band correction (the w row of the held state is not at its fixed point, ∂R/∂w tiny) enters `dmax` (`max(h0.dmax, mg_dmax!)`). C10/C13's trees had no TDC (neqn 17), which is why S6_auto1 converged in 55 iterations there. S9 and `fp3a1` have a w row that is at its fixed point and converge. The cure is to hold w with the other non-radiation unknowns (row and column of unknown `neqn` = 18 in `mg_restrict_band!` when TDC is on). Neither F_g boxing nor weighting concerns it. Until then gate 1 (MG NKCHECK) and the S6_auto1 MG window cannot run on this base.
**(b) IC, step 5 (`c2_icd`, `c2_icd.nwt`; DomainError at step 12).** Step 5 (jstep 4), attempts at Δt 2.4e9, 2.4e8, 2.4e7 s (θ = 0.5): iteration 1 is small (|δ|_W 0.12, 2e-2, 2e-3; unknown 5 = T at zone 99); iteration 2 has |δ0|_W = 1.1e9 (Δt 2.4e9) with the largest weighted entry **eq 3 (ρ) at zone 2, −6.9e8** and eq 2 (m) at zone 3 (−1.4e8), globalised by λ = 5e-9; the iterate then makes the TDC closure evaluate `log`/`sqrt` of a negative number (`_tdc!`, TitanResidFast.jl:964, `buoy_blob`) and the attempt ends as an exception; the largest true-residual row is E_g4 (eq 16) zone 99 with 2.4e-3 (≪ CONV 0.01, so it is not what fails). The group unknowns are not the large entries (eq 10 – 17 of the trace list show 0.0). In ref (`ref_ic6.nwt`) the same exception already ends the second stage of **step 1** (attempt 2, θ = 1) and the retries, and the run stops on it. **Cause: the full band step in the gas variables of the two innermost zones (ρ, m; the centre zones with dm = 3e-7 M☉) is 1e8 – 1e9, i.e. the Newton model there is not usable, and the TDC closure raises at the over-long iterate; it is a gas/TDC problem, not an F_g one**: boxing or weighting F_g in the trust region and `mg_dmax!` would not cure it (in ref the failure is the same exception). The group part of the IC improved: 4 accepted steps (ref 0 complete steps) before the failure.
**(c) S9, FLUXTIE 0.1,1 (9 TR-stage failures in 40 steps).** The divergence lines (`run.out`) show the last Newton corrections at the failure in x_H⁺ (eq 8, zone 124, 0.01 – 0.26) and x_H₂ (eq 9, zones 122 – 124): the chemistry at the ionisation/dissociation front; the group rows (eq 10 – 17) are 0.0 there. Not a group-row failure; F_g boxing is irrelevant.
**(d) S9, FLUXTIE 0,0.** No Newton problem (4 failures in 40 steps) but E_g1 < 0 (31 zones at the start, 87 at step 40, min −0.07 erg cm⁻³ at zones 124 – 210): the sinh parametrisation lets the group-1 energy density change sign when the flux tie is off, F/cE is then undefined. No cure was tried.

### 35.6 Step count and wall time, grey, 300 steps (TitanStack image, proto mode, 8 threads, c2 on node 2 and ref on node 3 at the same time; box load 25 – 70, so wall is ±10 %)
| window | accepted | Newton linear solves (J_b reused) | mat-vec | `fail_newton` | TR failures | Δt median | wall |
|---|---|---|---|---|---|---|---|
| zie3 S8, ref | 300 | 7521 (2093) | 17515 | 3892 → 3928 | 41 | 3.99e5 s | 6451 s |
| zie3 S8, c2 | 300 | **7505 (2085)** | 17451 | 3892 → 3928 | 41 | 3.92e5 s | **6231 s** |
| zie1 S16, ref (**100 steps, not 300**: Δt ≈ 30 – 120 s, 3300 s per 100 steps, 3.4 h per 300) | 100 | 7521 (1794) | 11758 | 17473 | 3 (rows) | 91.7 s | 3310 s |
| zie1 S16, c2 (100 steps) | 100 | **7058 (1764)** | 11183 | 17473 | 2 | 121 s | **3098 s** |
So at S8 the change is **−0.2 % in Newton solves and −3.4 % in wall (inside the noise)**, with the same failure and rejection counts (`rej_err` 55, DTERR limiter counts differ by single digits: w 108 / 114, z_H 149 / 143); at S16 (the dt-collapse window) **−6.2 % in Newton solves and −6.4 % in wall** with the same failure counter (`fail_newton` 17473 both, `rej_err` 251 / 250). The S16 window was cut to 100 steps (300 would be 3.4 h per run on this box); the 300-step S8 pair is complete. Wall times are the two nodes at the same time, not interleaved.

### 35.7 Runs and scripts
Run dir `runs/t_ruiz` (cores 16 – 31, one julia process per node, three at times): `c1_s9`, `c2_s9a`, `c2_s9b`, `c2_z3`, `c2_ic3`, `c2_ic100`, `c2_icd` (+ `.nwt`), `c2_z1`, `c2_z1d`, `c1_z1`, `ref_z1`, `ref_ic6` (+ `.nwt`), `fx_*`, `fz_*` (fixed Δt), `t300_*_s8`, `t100_*_s16`, `gates_out/summary.txt`, `dump9` (J_b dumps of the S9 start-up), `an/` (400-bit check), notes `ref_z1.note`, `mgz3_proto_c2.note`, `ref_mgz3p.note`. Scripts in `runs/t_ruiz/sc/` (`run1.sh` include-path launcher, `runimg.sh` image launcher, `fgce.jl` F/cE and E_g sign per group from `mg_rec.jls`, `stats.py`, `cmpfix.jl`) and in the agent scratchpad (`anruiz.jl`). Trees: `trees/c1` (45137f4 + merge, scales at the first dt), `trees/c2` (20377b5), `trees/ref` (22f3996). Images `tree-20377b58…`(-mg) and `tree-22f3996`(-mg). An earlier c2 (73a3849) had a comment swallowing the rest of a line in `mg_scales!` (UndefVarError `G`); its runs are in `outdated/` and amended away.

## 33. The positivity guard `EDD_POSITIVE` and the floor `MGCUFL`: audit; neither can be deleted (branch `noclamp` from 3eb90bc; Task C11, Tom's decision 24 Nov: no clamps)

**Result.** Both guards fire at the production states, so by the rule "delete where it never fires, report where it does" nothing was deleted and **no number changes**. The audit gave the trigger of every
firing and the principled replacement, below; Tom decides the scheme changes. What was added: (a) the census extension `SWEVER` (diagnostic, SWDIAG only), (b) census switches `mgcufl_floor_cu@g`, `mgcufl_floor_qs@g`,
(c) `MGES` got its own definition (same value). Bit-identity of the default path: §33.5.

### 33.1 Census method
`SWDIAG=1` (§29) records the side of a switch at the converged stage only. `SWEVER` (TitanDriver.jl `sw`, `swever_report`) is cumulative: the number of evaluations at which the condition of a switch was true, per zone,
over the whole run, every attempt, Newton iterate and J·v sweep included; one `SWE name total N zones k:count ...` line per switch at exit. A guard that never appears there never acted. Counts below are evaluations (the same
zone is evaluated about 100 times per step). Runs: `runs/t_noclamp/r_au_*` (code = this branch, NUMA 5 and 7); parser `swe.py`. "g0" is the grey closure, g1..g4 the four MGROUPS=4 groups (IR, optical, LW, ionising).

The guards behind `edpos()` are four: the **source clamp** (`cl_clamp_source`: the reconstructed edge values sl, sr of S − I_b clamped at −I_b), the **ray clamps** (`cl_clamp_ray_in/out`: ray intensities clamped at −I_b),
the **f guard** (f = 1/3 where K/J is not finite) and the **g guard** (g = 1/2 likewise). `MGCUFL` is applied at two places: `mg_cu` (c u_g of the zone's group fields, the star-light closure) and `sl_qt_mg` (q_g = c u_g / c u_g(step start)).

### 33.2 Where they fire (evaluations; zone: count)
| state | source clamp | ray clamps | f / g guard | MGCUFL |
|---|---|---|---|---|
| IC `lines 128`, 3 steps, grey | g0 zone 104 (outermost): 40 | 0 | f: all 100 zones, once; g: zone 104, once | n/a |
| zie1 S6_auto1, grey, 50 steps | g0 zones 39, 40: 5924 each (every evaluation) | 0 | 0 / 0 | n/a |
| zie1 S6_auto1, MG, 50 steps | g0 39, 40: 1498; g2 103–104: 52; g3 99–104: 4095 (104: 4011); g4 39–49: 12060 (39, 40: 4011, 41: 3993, 49: 45) | g4 zone 49: 45 (in) and 45 (out) | 0 / 0 | cu: g3 28 zones (77–104) once each; qs: g1 zones 87–103: 2176, g3 28 zones: 84, g4 zones 49–54: 386 |
| zie3 z19zie3S8, grey, 50 steps | g0 zone 123: 3028 | 0 | 0 / 0 | n/a |
| zie3 fp3a1, MG, 40 steps | g3: 7 zones 112–117 and 302 (112, 113, 302: 5284, 115: 5250, 117: 4664); g4 zones 113–117 (113, 114: 5284; 115: 4877; 116: 3959; 117: 1010) | g4 zones 115 (29) and 117 (1001) | 0 / 0 | cu: g1 44 zones (221–300), g3 114 zones (189–302); qs: g1 83 zones (219–301): 36204 (zones 290–300: 8642 each), g3 114 zones: 342, g4 zones 115, 117: 3556 |

### 33.3 What triggers each (values from instrumented copies, `wt_dbg`; the numbers are not kept in the tree)
- **Source clamp.** S is reconstructed in each zone as linear in τ, sl = S_k + ½Δτ_k σ_k, sr = S_k − ½Δτ_k σ_k, with the harmonic slope σ_k = 2ab/(Δ_m b + Δ_p a) (a = S_{k−1} − S_k, b = S_k − S_{k+1},
  Δ_m, Δ_p the half-sums of the optical depths). It is monotone only on equal Δτ: σ_k ≤ 2b/Δ_p, but the edge drop ½Δτ_k σ_k then exceeds b by up to Δτ_k/Δ_p ≤ 2 when Δτ_{k+1} ≪ Δτ_k. The edge value overshoots the
  neighbour and goes negative although S_{k+1} > 0. Measured: zie1 zone 39: S = (1.7e19, 1.4e18, 7.6e16), Δτ = (7.0e5, 1.1e5, 9.9e3), sr = −1.3e17; zie3 zone 123: S = (5.2e12, 8.2e11, 1.1e10), Δτ = (1.6e6, 2.6e6, 3.4),
  sr = −4.3e11 (S_{k+1} = 1.1e10). The groups g3, g4 (zie3 zones 113–117, S falling 4e9 → 1.3e7 → 19 over Δτ 1e6 → 4e3 → 3e2) are the same mechanism. At the outermost zone (IC zone 104, zie1 MG zone 104) the
  outer slope is bsf[b] = bsf[b−1] (a copy), applied over a zone whose Δτ is 1e-9 against S falling by 600: sr = −596 against S_b = 1.0. All of it: a steep exponential fall of S (T⁴ in the outer envelope, the
  ionised/neutral edge) over zones of very different Δτ. The clamp is active in every evaluation at zie1 zones 39, 40 and at zie3 zone 123, i.e. it is part of the production discrete solution there.
  **Replacement:** a positivity-preserving formal solution of the same (second) order: quadratic Bézier source with the control point limited to the interval of the neighbouring values (monotone, hence positive where S is),
  de la Cruz Rodríguez & Piskunov 2013, ApJ 764, 33 (DELO-Bézier: second- and third-order, no overshoot; verified on SciX as refereed, bibcode 2013ApJ...764...33D). It replaces the slope σ_k, the edge values and the
  clamp together; the discrete solution changes (at zie1 zones 39, 40 and zie3 123 everywhere), so it is a scheme change and not a deletion.
- **Ray clamps** (g4 only: zie3 zones 115, 117; zie1 MG zone 49). They fire in the same zones and groups as the source clamp and the negative c u_g of the ionising group (next item), i.e. where the group
  field itself is negative at the iterate. The trigger was not separated further (not instrumented): with a non-negative source and a non-negative incoming ray the exponential form of the ray cannot go negative, so
  the clamp is the same defect as the source clamp and should go with it if the replacement above keeps S and the inner-boundary ray non-negative (to be verified, not assumed).
- **f and g guards.** They never fire at any production state or MG state, including all groups. They fire at the IC only: one evaluation with **num = den = NaN at every zone** (the first Newton attempt of step 1,
  where the iterate diverged; the step is rejected afterwards: "divergence. jtry = 1"). The guard returns 1/3 (1/2) for a non-finite iterate, which the Newton failure then rejects as before. Without it fedd would be
  NaN in that attempt; whether the attempt is then rejected through the same path was not tested. **Replacement:** reject a non-finite iterate at the Newton level (a failure of the attempt, no quantity is invented);
  then the guard can go. That changes the control flow at the IC, not the solution of any accepted step.
- **MGCUFL, `mg_cu` and `sl_qt_mg`.** Two different triggers.
  (i) **c u_g negative:** raw c(E_g − E_cmb b_g) = −53 … −228 erg cm⁻² s⁻¹ in g1 (IR) at zie3 zones 221–223 and the outer zones 290–300 (the gas colder than the CMB absorbs the background: a
  physical deficit, not star light); −2.4e-7 against cu0 = 2.0e-6 in g4 at zie3 zone 117 and −18 against 29 in g4 at zie1 zone 54 (negative E_g of the ionising group at the front iterate, same zones as the source and ray
  clamps). The star-light closure cannot take a negative c u; the floor makes it 1e-60.
  (ii) **c u_g positive but below 1e-60:** g3 (LW) in the shielded gas, 6e-61 … 1e-67 at zie3 zones 189–207, smaller further out: below the photo-rates' relevance (1e-66 s⁻¹), floored to 1e-60.
  **Replacement:** the closure needs c u_g only through q_g = c u_g / c u_g,0 and W_g = c u_g/(4σT_c⁴ b_g). Carry q_g and W_g in the form of C9's `_qd` (value and partials in units of the denominator), with no
  floor: (ii) then needs no floor at all (a small positive q is a small positive q; the partials are formed in units of q, so the 0·∞ of four 1e-60 factors, the reason for 1e-60, does not arise);
  (i) is a case of the clamp problem above (negative E_g is a transport defect, to be removed at its cause, not floored in the consumer): where the group excess over the CMB is a real deficit (g1) the
  closure's star-light part should be defined as max(·, 0) of an excess, which is a (smooth) definition of the star-light fraction, not a floor on a divisor, and needs Tom's decision.
- **`MGES`.** A scale, not a floor: y = asinh(E/s) is a bijection for every s > 0, the solution does not depend on it, and it is used only where no balance exists (docs §22.3, MGRad.jl `mg_scales!`). It was
  *defined* as MGCUFL/c, which made it look like a consequence of the floor. It now has its own definition (the literal 3.3356409519815203e-71, the same double as before: bit-identical) and stays when MGCUFL is replaced.

### 33.4 Not touched
The other clamps seen in the same code stay as they are (not part of this task): `max(0, min(f, 1))`, the h clamp to [−1, 1], `clamp(s1/s0, 0, 1)` of GXEDD, `MGBFLOOR`, `MGEFL`. The census shows them (`cl_f<0_clamped` etc.) if wanted.

### 33.5 Gates
No guard was deleted, so the deletion gates (NKCHECK=2, restarts, ETOTMON, fp3a1 window) were not re-run: they are unchanged by construction (every edit is behind `SWDIAG`, or the equal constant).
Default path against 3eb90bc (`git archive` copy, same inputs, step lines and decompressed tstate compared with `cmp`): see the commit message and the line below.
Measured (SWDIAG off, 20 steps from zie1 S6_auto1, `runs/t_noclamp/cmp2.sh`): **grey** 28 step lines and the decompressed tstate identical to 3eb90bc; **MGROUPS=4** 36 step lines and tstate identical (the MGES literal and the census hooks change nothing).

## 34. Monotone quadratic Bézier source replaces the harmonic slope and the positivity clamps; the f/g guards are gone; `MGCUFL` cannot be deleted yet (branch `bezier` from 700e60e = popiii-proto Stage 1 + gate suite; Task C12, Tom's decision 24 Nov: no clamps)

**Result in one paragraph.** (1) The f = 1/3 and g = 1/2 guards are deleted in all three closure paths; every restart gate is bit-identical, only the IC start changes (34.1). (2) The harmonic source slope and its clamps (`EDD_POSITIVE`, source clamp, ray clamps) are replaced by the monotone quadratic Bézier source of de la Cruz Rodríguez & Piskunov (2013); the physics changes on purpose: NKCHECK=2 is equal (MG) or +3.6 % (grey, inside the gate's +15 %), ETOTMON closes as well as before, zie1 S16 is unchanged to 2.6e-4 in T, zie3 S8 and the zie3 MG window take 70× and 11× larger Δt (34.2). No ray intensity is clamped; rays with a negative total intensity occur only in the groups g2–g4 of the zie3 MG window and trace to negative group fields (34.2.6). (3) **`MGCUFL` could not be deleted:** c·u_g ≤ 0 remains at zie1 and zie3 (34.3); without the floor the MG steady solve fails at both restart states. Per the brief nothing was added; the zones and values are below and Tom decides. The floor deletion is kept on the side branch `bezier-mgcufl` (fede9d2), **not for merge**.

Commits on `bezier` (all `git archive` trees tested, images `tree-<sha>`): f3cd0c2 (C11's census cherry-picked: SWEVER, `MGES` literal, docs 33) → **496f3c0** C12.1 (guards) → **0a3aec9** C12.2 (Bézier; the gated commit of 34.2) → **e8461cc** C12.4 (SWDIAG census of c·u_g ≤ 0 with the most negative value; inactive without `SWDIAG`; the code path of every run below except the gates, which ran on 0a3aec9). Runs: `/zpool/nvme/data/tabel_scratch/titan_popiii/runs/t_bezier` (`runs/`, gate output `g/`, scripts `late.jl` (window comparison at the nearest time), `dtdiag.py` (antiphase of zones 45/46), `xrun.sh`/`job.sh`), reference 700e60e, gate runner `devtools/scripts/dev/gates.sh` (images per commit; NUMA nodes 5 and 7).

### 34.1 The f = 1/3 and g = 1/2 guards (C12.1, 496f3c0)
`fedd = edpos() && !(abs(den) > 0 && isfinite(num/den)) ? 1/3 : max(0, min(num/den, 1))` and `_gout`'s 1/2 are deleted in `eddfac!`, `eddfac_dual` and `closure_sens_mt!`; the SWDIAG ids `cl_f_guard_1/3`, `cl_g_guard_1/2` go with them. The clamps of f to [0, 1], g to [½, 1] and h to [−1, 1] stay (not part of the task, docs 33.4).
**Newton level.** A non-finite iterate already is a failed attempt in the existing code: an exception in the linear step is caught (`newton0!` returns false), a NaN `dmax` never satisfies `dmax <= conv` so the iteration runs to `niter` and returns false, and `newton!` ends with `all(isfinite, dn, tn)`; `step!` rejects `!finite_new()` after every stage. A first version added an explicit exit on `finite_new()` / non-finite `dmax` / non-finite true residual inside `newton0!` (12fc276); it changed nothing at any gate state and the IC trajectory was the same with and without it (step lines identical between 12fc276 and 496f3c0), so it was dropped (Trbdf2.jl is unchanged against 700e60e).
**Gates, 496f3c0/12fc276 against 700e60e** (`g/c1`, `g/c1b`): NKCHECK=2 grey 1.537e-10 (= 3eb90bc's), MG 2.306e-07; restarts zie1 S16 and zie3 S8, 50 steps: step lines and decompressed tstate identical; ETOTMON 2.127e-3 / 1.150e-3 identical; zie3 fp3a1 MG window 40 steps accepted, Δt median 9.195e3 s identical (gates 1, 3, 4, 5 on 12fc276; gate 2 on 496f3c0). **Gate 2 (IC, 40 steps, MGROUPS off) is not identical, and that is the guard's footprint:** attempts 1–3 of step 1 are identical, attempt 4 (Δt 2.41e7 s) converged before and is now rejected at its first iteration ("0.0 mv/step": the closure is NaN at its first evaluation, the 1/3 substitute had let the Newton iteration go on and converge), so step 1 takes four rejections instead of three (`fail 4` against `fail 3`) and the later Δt history differs. This is the one firing C11 found at the IC (33.2), now identified as attempt 4 and not attempt 1; no accepted step's solution is touched, but the trajectory from the IC differs. **Open (not investigated here):** *why* the closure of attempt 4 is NaN at its first evaluation (the state arrays left by the failed attempt 3, a stale `chifn`/`xkpn`/`plfn` or `ern`, are the candidates); the guard was hiding it.

### 34.2 Monotone Bézier source (C12.2, 0a3aec9)
**Equations (de la Cruz Rodríguez & Piskunov 2013, ApJ 764, 33, arXiv:1212.2737; checked against the paper's text, equation numbers are the paper's).** Nodes: the zone-centre source S_k (excess over I_b with VEF_BG), spacing h_k = (Δτ_k + Δτ_{k+1})/2.
* Eq. 6, 7: u = (x − x_k)/h_k, S(u) = (1−u)² S_k + u² S_{k+1} + 2u(1−u) C_k.
* Eq. 8, 9, 10: C⁰_k = S_k + (h_k/2) y′_k, C¹_k = S_{k+1} − (h_k/2) y′_{k+1}, C_k = (C⁰_k + C¹_k)/2.
* Eq. 11–14 (Fritsch & Butland 1984): α = ⅓(1 + h_k/(h_k + h_{k−1})), d₊ = (S_{k+1} − S_k)/h_k, d₋ = (S_k − S_{k−1})/h_{k−1}, y′_k = d₋d₊/(α d₊ + (1−α) d₋) if d₋d₊ > 0, else 0 (written d₋·[d₊/(α d₊ + (1−α)d₋)] with the bracket in `_qd`: no product that underflows in the empty groups, exact Dual partials).
* Control-point limit: "min(S_k, S_{k+1}) ≤ C_k ≤ max(S_k, S_{k+1})" (paper, Sec. 6, the text between Eqs. 31 and 32) — a switch, counted below.
* Integration, Eq. 19 and the α_k, β_k, γ_k that follow it: I_exit = I_entry e^{−δ} + α S_exit + β S_entry + γ C, α = (2 + δ² − 2δ − 2e^{−δ})/δ², β = (2 − (2 + 2δ + δ²)e^{−δ})/δ², γ = (2δ − 4 + (2δ + 4)e^{−δ})/δ² (α + β + γ = 1 − e^{−δ}). Appendix B: Taylor series; the paper gives three terms, here 15 terms for δ < ½ (the first three terms are the paper's δ/3 − δ²/12 + δ³/60, δ/3 − δ²/4 + δ³/10, δ/3 − δ²/6 + δ³/20; truncation < 1e-18; the closed forms cancel to δ³/3 of O(1) terms below that).
**Adaptation to the zone-centred layers (TitanCore.jl `bezier_layers!`, `_bzyp`, `_bzcoef`).** The ray sweeps integrate half-zone layers, so the interface values and per-layer control points are the de Casteljau sub-segments of the interval Béziers: the outer half of zone k is [0, t] of interval (k, k+1) with t = Δτ_k/(Δτ_k + Δτ_{k+1}) (control (1−t)S_k + tC_k), the inner half of zone k+1 is [t, 1] (control (1−t)C_k + tS_{k+1}); the interface value is S(t), shared by both zones (the old reconstruction was discontinuous). All values lie between S_k and S_{k+1}. **End nodes** (the outer boundary slope copy `bsf[b] = bsf[b−1]` and its inner twin): only one control point exists there (paper, Sec. 4.1) — the first interval uses C¹ only, the last C⁰ only — and the half zones outside the outermost nodes carry the end-node value (y′ = 0: there is no two-sided estimate, the paper's own rule for Eq. 14). That is first order in those two half zones and cannot overshoot (the old copy gave S_edge = −596 against S_b = 1 at the IC's outermost zone). Same function in `eddfac!` (Float64), `eddfac_dual` (Dual: J·v stays exact) and `closure_sens_mt!` (the CLOSJ sensitivities). **Deleted:** `EDD_POSITIVE`, `edpos()`, the source clamp, the ray clamps, `omde_over`, the harmonic slope in the spherical paths (the cvmgp/cvmgm slope remains in the planar μ = 0 branch of `eddfac!`, the Fortran-parity benchmarks; the planar branch is not part of the Pop III stack). **Consequence for the non-material built-in physics:** `EDD_POSITIVE` was off there, so SUBC/SUPC-type spherical benchmarks against libtitan no longer reproduce the Fortran formal solution (not in the gate; `popiii_regress` already failed 5 checks, POPIII_PROTO_GATE).
**Unit checks** (standalone copy of the functions): coefficients against quadrature of Eq. 5 for a quadratic source, 1e-15 relative for δ ≥ 0.3 (series branch continuous at δ = ½ to 1e-16); 2000 random steep sources (S over 30 decades, Δτ over 12): every layer value within the neighbouring node values, 0 violations; Dual Jacobian of all layer values against central differences 1e-9 – 1e-11 relative; sources of 1e-200 – 1e-214 with Dual partials finite.
**Gates, 0a3aec9 (and e8461cc for the windows), reference 700e60e** (Δt statistics from the snapshots, one per 5 steps; Newton-failure rejections counted in the run log):
| check | 700e60e | Bézier |
|---|---|---|
| NKCHECK=2 grey, zie1 S6_auto1 | 1.537e-10 | 1.592e-10 (+3.6 %, gate limit +15 %) |
| NKCHECK=2 MGROUPS=4 | 2.306e-07 | 2.306e-07 |
| ETOTMON zie1 S16, 300 steps: Σ\|imb\|/Σthr; max\|G\| | 2.126e-3; 2.44e-3 | 2.121e-3; 2.52e-3 |
| ETOTMON zie3 S8, 300 steps | 1.121e-3; 1.18e-3 | 1.070e-3; 1.36e-3 |
| zie1 S16 grey, 300 steps: Δt min/median/max; Newton-failure rejections | 1.06e6 / 4.95e6 / 2.60e7 s; 1 | 8.4e5 / 4.01e6 / 2.41e7 s; 2 |
| same: T_eff, L_ph, r_ph (zone) | 7317.71 K, 3.336e7 L☉, 2.5002e14 cm (52) | identical to the digits printed |
| same, largest changes at the matching step 63630 (times differ by 5e-3) | | T 2.6e-4 (zone 39), E_r 1.5e-2 (zone 88, E_r = 8e-8), x_H⁺ 2.5e-3 (zone 69) |
| zie3 S8 grey, 300 steps: Δt min/median/max; failures | 2.5e3 / 1.17e4 / 4.4e4 s; 0 | 3.1e4 / 8.4e5 / 2.0e6 s (×72); 1 |
| same: T_eff, L_ph, r_ph | 4164.9 K, 2.95e4 L☉, 2.2958e13 cm (zone 124) | 4060.0 K, 3.16e4 L☉, 2.5002e13 cm (zone 125) at 300 steps (the window is 0.11 yr against 6.4 yr) |
| same, largest changes at matched time (test snapshot of step 32015, 2e6 s from the base's last) | | T 1.4e-2 (zone 119), E_r 0.15 (zone 121), x_H⁺ 0.26 (zone 121): the front zones 119–121; T_eff 4164.9 vs 4167.3 K |
| zie3 fp3a1 MG, 40 steps (gate 5) | 40 accepted, Δt median 9.195e3 s, failures tr/bdf 1/0, limiter E_g4 zone 111 | 40 accepted, Δt median 1.077e5 s (×11.7), failures 7/0, limiter E_g4 zone 113; T_eff 4553 → 4366 K; at the nearest time T 6 % (zone 111), x_H⁺ ×2.6 (zone 111) |
| zie1 c5_dA MG, 50 steps: Δt min/median/max; limiter | 421 / 2.01e3 / 4.0e3 s; z_H zones 45 (27), 46 (16), 44 (5) | 245 / 2.74e3 / 1.24e4 s; z_H zones 47 (23), 45 (16), 46 (10) |
| same: antiphase 45/46 of EV2, QF2; rms z3/y of EV2 (zone 45 / 46) | 50/50, 47/50; 0.69 / 0.35 | 47/50, 44/50; 0.63 / 0.38 |
(Reference values of C9 (49/50, 0.54/0.32 at mgsmooth, 0.27/0.15 at mgprod) are for other trees; the like-for-like base here is 700e60e.)
**What this says.** (a) The grey late restart at zie1 S16 is unchanged to 3e-4 in T: the source clamp that acted there at zones 39, 40 (C11: every evaluation) gave a source that the Bézier reproduces; Δt is 19 % lower, one more failure. (b) At zie3 the clamp at zone 123 (C11: 3028 evaluations in 50 steps, S falling 5.2e12 → 8.2e11 → 1.1e10 over Δτ = 1.6e6, 2.6e6, 3.4) had held Δt at 1e4 s; with the Bézier the same restart takes Δt = 8e5 s median. At equal time the profiles agree to 1.4 % in T and 15 – 26 % in E_r and x_H⁺ at the ionisation front (zones 119 – 121), and r_ph, T_eff stay the same to 6e-4 — a smoothing of the front, not a different front; the comparison at equal time is coarse (snapshots every 5 steps; the test's snapshots are 4e5 s apart). A convergence study in Δt was not done. (c) **The front ring is not driven by the source clamp:** at c5_dA the antiphase of zones 45/46 and the EV2 rms are unchanged within noise (47/50, 0.63/0.38 against 50/50, 0.69/0.35), Δt median +36 %, the limiter moves from z_H zones 45/46 to 47/45/46.
**Switch census (SWDIAG, `SWE` lines; counts are evaluations, one zone is evaluated ≈ 4000 – 5600 times in 50 steps; runs `f_z1g`, `f_z1m`, `f_z3g`, `f_z3m`).** The control-point limit (`bz_ctrl_limited`) at the zie1 ionisation front, zones 39 – 49: **grey: never** (the old clamp acted at zones 39, 40 in every evaluation); MGROUPS=4 from S6_auto1 (4165 evaluations): g1 (IR) zone 41 in 4165, g4 (ionising) zones 47, 48, 49 in 3985, 4096, 4037 (and 50 – 53, 70 – 72, 94: 2374 – 4165), g2 and g3 none in 39 – 49 (g2 zones 81, 82, 98, 99, g3 zones 102, 103 occasionally). zie1 grey elsewhere: none. zie3 grey S8 (4930 evaluations): zones 121 (2921), 122 (3801), 124 (423), 126 (637), 127 (2530), i.e. the front zones; zie3 fp3a1 MG (4743): g0 113 – 116 (1558, 1558, 1537, 811), g1 and g2 113 – 116 (4743 – 4681), g4 108 – 111 (4743 each) and 117, g3 293, 301. The node-slope zero (extremum, y′ = 0, the paper's rule) is the common switch of the profile's turning points (zie1 grey zones 53 – 55, 98, 101; zie3 grey 39, 44, 47, 94, 248 – 267 at ~every evaluation).
**Negative ray intensities (counted, never clamped; `ray_total<0_in/out`):** zie1 S6_auto1, grey and MG: **none**. zie3 S8 grey: none. zie3 fp3a1 MG: g2 inward 289 evaluations in zones 173 – 190 and outward 4965 in zones 178 – 219+ (43 – 47 evaluations per zone from 190 out: a pattern of one or two states per step, not the persistent profile); g3 inward and outward zones 115 – 118 (up to 190) and 187 – 198; g4 zones 115 – 118 (zone 117: 844 in and out of ≈ 4743). They sit in the zones where the group field c·u_g or E_g is negative at the iterate (34.3: g3 zones 115 – 118, g4 zones 115 – 118, g2 zone 189, 196): a source S ≤ 0 with the exponential form cannot give a positive intensity, so these are the transport defect of the negative field (33.3) and not of the quadrature; not clamped.

### 34.3 `MGCUFL` (floor) — not deleted; zones and values (side branch `bezier-mgcufl` fede9d2, NOT for merge; `bezier` keeps the floor)
`mg_cu` and `sl_qt_mg` without the floor (c·u_g taken as it is, q_g = c·u_g/c·u_g,0 and W_g through `_qd`): positive values down to underflow work (the 1e-60 floor was only needed against 0·∞ of four 1e-60 factors; with `_qd` partials in units of the denominator the tiny positive values of 34.3(ii) are harmless). **Without the floor the MG steady solve fails**: from zie3 fp3a1 `MGRADSOLVE: newton FAILED in 2 iterations ... last dmax 4.0` ("the steady radiation solve did not converge"; nothing runs; NKCHECK=2 MG at zie1 S6_auto1 has no listing for the same reason), grey unchanged (NKCHECK 1.592e-10, S16 and S8 50 steps and the IC bit-identical to 0a3aec9). The MG t0 solve belongs to the `mgstart` work (C10) and was not touched.
**Census of c·u_g ≤ 0 after the Bézier change (e8461cc, `MGCU0` lines at exit; most negative value seen at any iterate, erg cm⁻² s⁻¹).**
* zie1 S6_auto1, MGROUPS=4, 50 steps: **g1 (IR) zones 87 – 103**: −9.6 (87), −144 (88), −257, −343, −405, −446, −470, −480, −490, −497, −502, −506 (98), −505, −491, −472, −508 (102), −576 (103) — the gas colder than the CMB absorbs the background, a physical deficit; **g4 (ionising) zones 49, 50, 51, 54: −8.6e8, −1.7e8, −4.0e5, −37.5** (the front iterate, negative E_g4); g3 zones 87 – 97: −2.0e-197 (round-off at the underflow level, 11 evaluations).
* zie3 fp3a1, MGROUPS=4, 40 steps: **g1 zones 220 – 301**: −112 (220) to −750 (235), −175 over zones 247 – 289, −125 … −500 at zones 290 – 301; **g2 zone 189: −2.97e6, zone 196: −7.7e3**; **g3 zones 115 – 118: −2.5e4, −3.0e3, −0.58, −3.0e-3**, zones 189 – 220: −1e-13 … −3e-22 and zones 248 – 281: −2e-197; **g4 zones 115 – 118: −26, −0.34, −3.3e-5, −1.2e-6**, zone 189: −5e-14.
**Open.** Negative values remain in the physical CMB deficit of g1 (zie1 87 – 103, zie3 220 – 301) and in the front iterates of g3/g4 (negative E_g at the iterate, the same zones as the negative rays above). Per the brief: no `max(·, 0)` was added; whether the star-light closure should be defined from the non-negative excess (a smooth definition of the star-light fraction, 33.3) or the group rows should keep E_g ≥ 0 at the front is Tom's decision.

### 34.4 Hand-over
`bezier` = f3cd0c2, 496f3c0, 0a3aec9, e8461cc (+ this section). The merge sha for the convection session is the docs commit on top (see the final report). Not done: a Δt convergence test of the Bézier front at zie3; the cause of the NaN closure at IC attempt 4 (34.1); the planar μ = 0 branch keeps TITAN's harmonic slope.

## 36. The MG start-up holds every non-group unknown; `ruiz` merged with popiii-proto 3484968 (branch `ruiz`, Task C15)

Section numbers: the merge brought proto's §33 (EDD_POSITIVE/MGCUFL audit) and §34 next to mgstart's §33 (zero pivot); both are kept as they came. `MGES` is proto's value (independent of MGCUFL); `MGSTEADY` (declared, unused since §32) is gone.

### 36.1 Change (commit 75e9a2c)
`MGRad.mg_restrict_band!` (the band of the start-up solve, §26/§32) held unknowns 1 … `MGI0` only. It now holds **every unknown that is not a group E_g or F_g**, derived from the layout: group unknowns are `MGI0+1 … MGI0+2G`; every other index (1 … MGI0 and everything above, i.e. the TDC w = unknown `neqn`) has its row replaced by the identity with zero right-hand side and its column zeroed in the group rows. No index is hard-coded. This is Tom's C5 decision (hold the whole gas state), not a scheme change; with the old range the w row (eq 18) was free in the "gas held" solve (§35.5a). The residual side is the same loop: held rows are identity rows, rhs 0. Merge (0cf7f41): conflict only in `MGRad.jl` constants and the docs.

### 36.2 Gates against popiii-proto 3484968 (`scripts/dev/gates.sh`, `--include-path --nocache`, nodes 2,3, proto mode; run dir `runs/t_mgc15/gates_out`, trees `trees/new` = 0cf7f41, `trees/ref` = 3484968)
* **Gate 1 NKCHECK=2 (zie1 S6_auto1, 5 steps)**: grey **3.034e-10** (about 3e-10 of the reference value; the table constant 1.5e-10 is stale); **MGROUPS=4 4.109e-7** (table constant 2.306e-7; no earlier base reached NKCHECK in MG, so this is the first value; start-up solve converged in 5 iterations, true residual 1.9e-8, 627 s).
* **Gate 3**: both 50-step windows complete; the step lines differ from 3484968 (by design: Ruiz).
* **Gate 4 ETOTMON (imb/thr)**: S16 **2.175e-3 vs 2.172e-3 (+0.1 %) PASS**, S8 5.637e-4 vs 5.637e-4 PASS. At 3484968 the S16 window is a different one from C14's 22f3996 ref (1.09e-3): the +23 % of C14 is not reproduced against the new reference. Per unit simulated time (`sc/etpt.py`; sum over the 50 steps of the tr+bdf ledger): S16 new covers Σdt 2.71e5 against 1.76e5 for ref (50 steps each) at the same summed |imbalance| (8.85e48 vs 8.84e48), so the imbalance per unit time is 3.3e43 vs 5.0e43 (0.65 ×); S8 identical (Σdt 2.26e7, 2.764e36). The converged solutions at fixed Δt were shown equal in §35.4 (T 7e-10).
### 36.3 MG states (include path, ref-mode env, node pins 16–23 / 24–31; `runs/t_mgc15/n_*`)
| state | start-up solve | steps |
|---|---|---|
| zie1 `S6_auto1`, 50 steps | **converged, 4 iterations, true residual 2.5e-3**, 629 s (C14: 1001 iterations, not converged) | all 50 steps complete (EXIT 0, 2619 s); printed rows (22 of them): Δt median 6.9 s (0.07 – 26), `fail_newton` counter 5452 at the end, TR-stage failures 4781 → 4781 and BDF 609 → 611 over the printed rows; limiter mix T@47, E_r@18, rho@17 |
| zie3 `fp3a1`, 40 steps (gate 5) | 13 iterations, 1.6e-7 | **40 accepted**, Δt median **8.6e4 s** (1.5e4 – 3.6e5; gate ≥ 7.2e3), Newton failures 784 → 787, limiter E_r@110 |
| zie3 `S9` (FLUXTIE 0.1,1), 40 steps | 6 iterations, 1.5e-5 | 40 accepted, Δt median 3.7e4 s (1.8e3 – 1.1e5), TR-stage failures 6, BDF 0, limiter T@122 (24), rho@118 (7) |
| IC, 100 steps | 3 iterations, 7.6e-4 | **stops after step 18 with DomainError in `_tdc!`** (Δt 1.5e9 → 0.03 s, 21 Newton failures; Δt median 0.18 s) |

### 36.4 The IC DomainError in `_tdc!` (reported, not fixed; belongs to the convection session)
Reproduced identically (same argument −0.7341623053385138). Instrumented copy `trees/dbg` (adds a print before TitanResidFast.jl:963). **The failing statement is not in the buoyancy formulas (gδ/H_P, δ_b, a, ω, U) but before them, `ΔlnP = log(Pp / Pm)` at line 963** (the first quantity of the interface loop; it throws before `buoy_blob` is reached). Interface k = 6: Pm = pgn[5] + f_Edd ern[5] = **−1.5824e-8** (pgn 3.1636e-8, ern[5] = **−1.4238e-7**, f·ern = −4.746e-8), Pp = +1.1617e-8 (ern[6] = −6.006e-8), Pp/Pm = −0.73416. The Newton iterate has **negative E_r in zones 5–6 (interfaces 5–10 in the 28 reports), large enough that p_gas + f E_r < 0**; `gk > 0`, T and ρ ratios are fine (tn ratio 1.0000, dn ratio 1.0000). 28 such lines in the failing attempts at interfaces k = 6 – 12 (15 at k = 6). The accepted state (step 18) has E_r > 0; the negative value is the iterate of the next attempt. Reproducer: `runs/t_mgc15/repro_ic_tdc/` (checkpoint `m2c_icdom.*` at step 18, `README.txt`: env and command; restart from the checkpoint not tested).

### 36.5 Open
Same as §35.5(b)(c)(d) except (a) (cured). The IC TDC failure is a negative-E_r iterate reaching the TDC pressure log; the gas/radiation band step in the innermost zones is what makes it, as in §35.5(b). Scripts: `runs/t_mgc15/sc/` (`g134.sh`, `qN2.sh`, `qN3.sh`, `qD.sh`, `etpt.py`).

## 41. Three solver decisions of Tom (25 Nov): the MG flux rows are measured by their own F_g column; the MG initial trust radius is 4; the MG start-up step is Δt_0 = 100 t_lc (branch `mgconv` from popiii-proto 699cb5d; Task C21)

Commits (one per decision, on top of a diagnostics-only commit; no switch added, the replaced paths are deleted): 59339e5 diagnostics (below), **6d4776a decision 1**, **9a8dace decision 2**, **c30320d decision 3**, 2d6e158 NKCHECK diagnostics. Reference for every "before" number: 59339e5 = 699cb5d + the `MGTIE` line (print only; the solution is 699cb5d's). Runs: `runs/t_mgc21`, TitanStack images of each tree (`mkimage.sh`), proto mode, 8 threads on NUMA nodes 2, 3, 5, `PRINTEVERY=1`, `TAG=_c21`.

### 41.1 Decision 1: row measure of the code-9 (F_g) rows = their own diagonal
`NewtonKrylov.bandlu(ne, nb, k0, code, act)`: for every active F_g row r, `sc[r] = 1/|∂R_r/∂F_g|` with ∂R_r/∂F_g the diagonal entry of J_b (`e00[i,i,k]`); all other rows keep `sc = 1/max|row of J_b|`; the grey F_r rows are unchanged. A zero or non-finite diagonal of an active flux row is an `error` (no floor); it never occurred. `S.sc` is the one measure of every consumer: `trueres` (the TRTOL convergence test and `Trbdf2.TRUERES`), the NKD/NKR diagnostics (`|R|_sc`, `NKSCAN`) and the NKCHECK row listings; the merit (`merit`, `stepsize`, `capfraction`) and `mg_dmax!` use the weights `wt`/`wtr`, not `sc`, and are not touched (`sc` is "measure only", as documented at `bandlu`).
* **Range at the gate states** (NKCHECK runs, MG, over every band build of the 5-step window; `FDIAG`): |∂R/∂F_g| min 6.5e-15 (S6_auto1), 3.4e-14 (c5_dA) … max 1.6e48 / 8.2e47 (the F_g unknowns carry the nom scale; the empty groups have F ~ 1e-15, so the absolute value spans the groups); never zero or non-finite. Relative to the old measure (row maximum): **smallest |diagonal|/row maximum 2.2e-10 (c5_dA, block 102, equation 11 = F_g1)**, i.e. the old `sc` was too small by up to 4.5e9 in the F_g rows, exactly the TIEFRAME entry of §40. S6_auto1: see the table below.
* **Effect on the accepted states of c5_dA_j23424** (`c5_n`): F_g1/(cE_g1) at zones 50 / 60 / 90 is 1.27 / 1.10 / 0.017 at the first accepted step (k = 23425), 0.83 / 0.98 / 9.1e-4 at k = 23450 and 0.83 / 0.98 / 9.0e-4 at k = 23480, against the tie values h ≈ 0.8 / 1.0 / 1e-3 (the §40 base iterate: 6.4 / 2.7 / 0.13).
* **Decision 1 alone does not pass c5_dA_j23424:** the tree 6d4776a (`ab_c5_t1`) ends with "failure to converge after 60 attempts (jstep 23423)", like 699cb5d (`c5_r`). **Decision 2 is what lets the step through** (the new tree passes all 60 steps; decision 3 does not enter, the restart carries the group fields).
* **Does decision 1 change a window that passed?** S16_tdc (50 steps): 6d4776a is identical to 699cb5d (Δt median 234.7 s, 1 TR + 5 BDF failures, 837 Newton linear solves). fp3a1 (40 steps): 6d4776a Δt median 9.46e4 s (699cb5d: 8.35e4), 8 TR failures (4), 1713 linear solves (1396), start-up solve 13 iterations like 699cb5d. No window fails; none has a row that cannot reach TRTOL (largest refused residual at every window: see `Newton true-residual test` lines, 0 refused in `s16mg_n`).
* **Grey F_r rows (not changed; Tom decides).** The same blindness exists: NKCHECK, grey, rows with tie weight > 0: **zie3 S8** 178 tie rows, max|row|/|∂R/∂F_r| from 45 to 9.0e10 (block 300), max|F/cE − h| 0.158 (block 123); **zie1 S16_tdc** 47 tie rows, ratio 9.4e4 … 2.3e11 (block 102), max|F/cE − h| 0.27 (block 57); zie1 S6_auto1 (all active F_r rows) 1 … 7.3e6. So in the grey tie region the F_r residual enters `trueres` with a weight 1e-2 … 1e-11 of its own-column measure. At accepted states of the 50-step grey windows F/cE − h is O(0.1–0.3) (the metric uses the mean of the two zone energies, the tie uses the upwind one, so 0.1–0.3 is not by itself a defect). Not changed.

### 41.2 Decision 2: MG initial trust radius 4; decision 3: MG start-up Δt_0 = 100 t_lc
* `NewtonKrylov.krylov!`: the radius of the first iteration of every Newton solve is `TX.MG[] ? 4.0 : GLOB.delta0` (grey: `GLOB.delta0` = 0.5, bit-identical). `GLOB.deltamax` is 4.0 (the box of the logarithmic unknowns and the cap of the radius), so deltamax ≥ 4 holds; the radius grows from 4 as before (`TRR` update unchanged). The MG start-up solve (`mg_radsolve!`) is a Newton solve and starts at 4 too.
* `PopIIIRun.mg_radsolve!`: `dtr = 100 tlc`; the `MGRSDT` switch and its options (`tlc`, `100tlc`, `dt`) are deleted; docstring and report line updated (§32.1 and §36 table headers amended: they described Δt_0 = t_lc). `mg_scales!` uses `MGDT0` as since §35.
* **Start-up (fp3a1, S9, S16_tdc, S8)**: Newton iterations / true residual of the start-up solve, 699cb5d → mgconv: fp3a1 13 (1.6e-7) → 8 (6.6e-4), S9 6 (1.5e-5) → 6 (9.9e-6), S16_tdc 6 (8.6e-7) → 5 (5.6e-5), S8 14 (3.3e-6) → 7 (3.3e-5) (the residual is now measured in the F_g-diagonal units for the F rows: not comparable). **E_g1 below the CMB** (c·(E_g1 − E_cmb b_1) < 0, accepted states from `mg_rec.jls`, identical at all recorded steps): S9 **22 zones (257 – 281, min −0.22 E_cmb b_1) → 12 zones (271 – 290, min −2.6e-5)**; fp3a1 **23 zones (234 – 259, min −0.21) → 11 zones (264 – 288, min −8.7e-5)** (cf. §37: 22/23 → 10/11 zones at 4e-5 – 9e-5 with the same Δt_0 in the old tree).

### 41.3 Gates (new = c30320d images, ref = 59339e5; proto mode, `PRINTEVERY=1`; `MGTIE` = max over accepted steps of |F_g/(cE_g) − h_g| at interfaces with tie weight > 0, E_g the mean of the two zones, which is not the upwind E of the tie row)
* **NKCHECK=2 (2-norm rel, eps ×1)**: grey S6_auto1 3.034e-10 (reference 3.03e-10); MG S6_auto1 4.062e-07 (4.1e-7); MG c5_dA 4.128e-07; grey zie3 S8 3.611e-10, grey zie1 S16_tdc 3.072e-10 (unchanged by construction: `sc` is not in the product).
* **Grey bit-identity**, zie3 S8, 50 steps, new vs 59339e5: decompressed `tstate` identical (md5 28ccc8c2…), the DTERR lines identical (`run.out` `SAVE=sv`, `runs/t_mgc21/s8g_{n,r}`). 59339e5 differs from 699cb5d only in a print under `TX.MG[]` and in NKCHECK output.
* **MG windows** (accepted steps; Δt median; TR/BDF/BE failures; Newton linear solves per step, start-up included; max MGTIE; refused-by-TRTOL convergences):

| window | 699cb5d (ref) | mgconv |
|---|---|---|
| zie3 fp3a1, 40 | 40; 8.35e4 s; 4/0/0; 35.8; 0.247; 39 | 40; 4.36e4 s; 10/0/0; 45.1; 0.247; 451 |
| zie3 S9 (FLUXTIE 0.1,1), 40 | 40; 4.15e4 s; 6/0/0; 23.3; 0.191; 0 | 40; 1.22e4 s; 10/0/0; 17.0; 0.189; 5 |
| zie1 S16_tdc, 50 | 50; 235 s; 1/5/0; 17.1; 0.320; 1 | 50; 127 s; 6/0/0; 16.5; 0.315; 0 |
| zie3 S8 MG, 50 | 50; 5.16e5 s; 2/0/0; 27.3; 0.248; 0 | 50; 2.54e5 s; 8/0/0; 19.9; 0.251; 18 |
| zie1 c5_dA_j23424, 60 | **0: "failure to converge after 60 attempts (jstep 23423)"** | **60; 147 s; 3/2/0; 49.4; 0.379; 4: step 23425 passes** |

No MG window that passed on 699cb5d fails. There were no resets (`nrepeat` 0 everywhere). The step 23425 (the k = 23424 restart) passes; the tie at the accepted states is satisfied (F_g1/cE_g1 0.83 / 0.98 / 9e-4 at zones 50 / 60 / 90 against h 0.8 / 1.0 / 1e-3). **The Δt medians of the other four windows are 0.5 – 0.3 of 699cb5d and the TR failures more numerous** (the gates.sh criterion "dt median ≥ 0.8 × 9e3 s at fp3a1" still holds: 4.4e4). MGTIE is not improved by decision 1 at the accepted states of the windows that already passed (0.19 – 0.32 before and after).
* **Which decision costs step size** (ablation trees, same windows; 6d4776a = decision 1; d3only = 59339e5 + decision 3; 9a8dace = decisions 1 + 2):

| window | ref | dec 1 | dec 3 only | dec 1+2 | dec 1+2+3 |
|---|---|---|---|---|---|
| S16_tdc Δt median; TR/BDF fails | 234.7; 1/5 | 234.7; 1/5 (identical) | 234.8; 1/5 | 127; 6/0 | 127; 6/0 |
| fp3a1 Δt median; TR fails; solves/step | 8.35e4; 4; 35.8 | 9.46e4; 8; 43.9 | 6.40e4; 4; 34.5 | 7.29e4; 9; 36.6 | 4.36e4; 10; 45.1 |

At fp3a1 every decision moves the numbers (decision 1: more Newton work and TR failures, decision 2: TR failures 4 → 8–9, decision 3: Δt median 8.35e4 → 6.4e4 through a different start-up state); the sum is Δt 0.52 ×, 10 TR failures. **At S16_tdc decisions 1 and 3 leave the trajectory unchanged and decision 2 (radius 4 instead of 0.5) halves Δt (the first Newton step of each solve is taken with radius 4 instead of 0.5; the mechanism was not analysed further).** Decision 2 is also what lets c5_dA_j23424 through (decision 1 alone fails the same way as 699cb5d: `ab_c5_t1`). A radius of 4 therefore trades step size in the windows that already ran for the one that did not; Tom decides whether it is wanted where the 0.5 radius converged.
* **ETOTMON** (ledger over the 50-step windows, MG; Σ imbalance / simulated time, and |Σ imb|/Σ thr): S16_tdc 699cb5d −6.3e39 erg/s (5.2e-3) → mgconv −4.1e39 erg/s (3.6e-3) (t_sim 9.3e3 → 4.9e3 s); S8 +2.85e36 erg/s (6.0e-4) → +2.98e36 erg/s (5.4e-4) (t_sim 2.1e7 → 8.8e6 s). Unchanged within 5 % per unit time at S8, 35 % lower at S16_tdc.
* **Failures of TRTOL**: none; the refused counts above are Newton convergences the stricter F-row measure sent back for another iteration (largest refused residual 4.8 at S8, 0.17 at fp3a1, TRTOL·conv = 0.01). Every window completed, so every refused solve reached TRTOL in a later iteration or attempt; no row was found that cannot reach it (not analysed row by row).

### 41.4 Files
Run dir `runs/t_mgc21` (`job.sh`, `q?.sh`, `met.py`, `cmb.jl`, `et.py`, `fz.jl` in the session scratchpad); logs `<label>/run.out`; labels: `nkg_s6 nkm_s6 nkm_c5 nkg_s8 nkg_s16` (NKCHECK, pre-diagnostics), `nk2_*` (NKCHECK of 2d6e158), `mgz3_{r,n} mgs9_{r,n} s16mg_{r,n} s8mg_{r,n} c5_{r,n} s8g_{r,n}`, `ab_*` (ablations). Nothing pushed.

### 41.x Decision update (Tom, 26 Nov 2026)
- **Decision 2 is reverted (828ed0c).** The initial trust radius stays at 0.5 for MG and grey alike. The ablation shows
  radius 4 alone halves the MG Δt: S9 4.15e4 → 1.31e4 s, S8 5.16e5 → 2.15e5 s, S16_tdc 235 → 127 s. The extra failures
  are all plain Newton divergences after an undamped first step.
- **The merged code is decisions 1 + 3,** which is tree A of the ablation. Δt median against 59339e5:
  - fp3a1 7.87e4 vs 8.35e4 s;
  - S9 3.78e4 vs 4.15e4 s;
  - S8 MG 4.25e5 vs 5.16e5 s;
  - S16_tdc 234.8 vs 235 s.
- **zie1 c5_dA step k = 23425 still fails** at radius 0.5. Next step: a trust-region growth (ratio-test) study.

## 42. Grey F_r rows measured by their own column (commit 27faa9e); zie1 c5_dA step k = 23425: trust-region diagnosis and policy study (branch `trgrow` from mgconv dece4e8; Task C22)

Runs: `runs/t_mgc22` (job.sh, `met.py`, `et.py`, `c22sum.py`, queue scripts `q*.sh`), TitanStack images of each tree, proto mode, 8 threads on NUMA nodes 2 and 3, `TAG=_c22`. Scratch trees (not committed): `dev/trees/dece4e8p` (= dece4e8 + the FRTIE print, the grey reference), `dev/trees/c22_diag` (dece4e8 + the `C22TRACE` trace), `dev/trees/pol` (dece4e8 + env-selected policies `C22POL`). Nothing pushed. The tree merges into popiii-proto f91d128 without conflicts (merge-base dece4e8; f91d128 does not touch NewtonKrylov.jl or PopIIIRun.jl).

### 42.1 Part 1: the grey F_r rows (code 7) are measured by their own diagonal (27faa9e)
* `NewtonKrylov.bandlu`: for every active F_r row `sc[r] = 1/|∂R_r/∂F_r|`, the same as the MG flux rows (§41.1); a zero or non-finite diagonal is an `error` (no floor). One code path: `code[i] == 9 || code[i] == 7`. `S.sc` is the single measure of `trueres` (TRTOL test, `Trbdf2.TRUERES`), the NKD/NKR lines and the NKCHECK row listings, so all three use it. The merit, `stepsize` and `capfraction` use the GMRES weights `wt`/`wtr`, not `sc` (as in §41.1), and are untouched. New print `FRTIE` (PopIIIRun, every PRINTEVERY line): max |F/(cE) − h| at tied interfaces (tie weight > 0, E the mean of the two zones), the grey twin of MGTIE.
* **Diagonal range |∂R/∂F_r| over the active rows** (NKCHECK, `FDIAGR`): S6_auto1 0.45 … 7.7e38 (smallest diagonal/row maximum 1.4e-7, block 102); zie3 S8 3.2e-3 … 8.7e30 (1.1e-11, block 300); zie1 S16_tdc 0.72 … 9.3e38 (4.3e-12, block 102). Never zero. With MGROUPS the F_r row of the group run is the identity (diagonal 1, min = max = 1), so **MG is bit-identical** (below).
* **NKCHECK=2** (2-norm rel, ε×1): S6_auto1 3.034e-10 (ref 3.03e-10), zie3 S8 3.611e-10 (3.611e-10), zie1 S16_tdc 3.072e-10 (3.072e-10); MG S6_auto1 4.109e-07 on dece4e8 and on the new tree (§41: 4.1e-7).
* **300-step grey windows**, new (27faa9e image) against dece4e8p (print only); dt median; fail_tr / fail_bdf; Newton linear solves per step; max |F/cE − h| (FRTIE); end state; ETOTMON imbalance per unit t_sim:

| window | dt median | fail_tr/bdf | solves/step | FRTIE max | T_c, T_eff, L_ph, r_ph at the end | ETOT imb/t_sim (erg/s) |
|---|---|---|---|---|---|---|
| zie3 S8 new | 4.588e5 s | 34/0 | 24.80 | 0.206 | 1.2154e5 K, 4115 K, 1.69e4 L☉, 256 R☉ | +2.7208e36 |
| zie3 S8 ref | 4.473e5 s | 36/0 | 24.72 | 0.207 | 1.2154e5 K, 4039 K, 1.57e4 L☉, 256 R☉ | +2.7210e36 |
| zie1 S16_tdc new | 128.9 s | 0/49 | 13.59 | 0.266 | 1.40267e8 K, 4097 K, 9.12e6 L☉, 5995 R☉ | −8.909e39 |
| zie1 S16_tdc ref | 130.1 s | 0/50 | 13.40 | 0.266 | 1.40267e8 K, 4098 K, 9.13e6 L☉, 5995 R☉ | −8.916e39 |
| zie1 S4 (cklib) new = ref | 4.694e5 s | 6/53 | 25.36 | 0.239 | 2.971e5 K, 6848 K, 1.19e6 L☉, 774 R☉ | +1.863e38 |

S4 is bit-identical (all step lines equal); S8 and S16_tdc differ in the third digit of Δt and by one or two failures: no window gets worse and the state at the end agrees. **F/cE − h at accepted tied interfaces does not change** (max 0.21 / 0.27 / 0.24 in both trees, at the same zones): the tie rows were already satisfied to TRTOL where it matters; the blindness of §41.1 changes which Newton convergences are accepted, not the accepted state. (T_eff and L_ph of S8 differ by 2–8 % at step 300 because the photosphere sits on a steep T(r) edge: the end values depend on the last accepted Δt.)
* **MG windows are bit-identical** new vs dece4e8 (the perf.csv step/t/dt columns of fp3a1 40, S9 40, S8 MG 50, S16_tdc 50 are equal): see the baseline table in 42.4.
* **New grey reference** (the gates.sh bit-identity gate, 50 steps from zie3 S8, `SAVE=sv`, proto mode, image of 27faa9e): decompressed `tstate` md5 **9669007472853bdc54757d1dc57780c3**; files in `runs/t_mgc22`: `g8s_n/ck/m2c_sv.tstate.gz`, `grey_ref_s8_50.tstate.md5`, `grey_ref_s8_50_steps.perf.csv` (the 51 step lines), `grey_ref_s8_50_dterr.txt`. The old reference md5 (28ccc8c2…, §41.3) is superseded for zie3 S8 grey; zie1 S4-type states are unchanged.

### 42.2 Part 2 premise: the code has no ratio test and no radius update (since a9e03af)
`NewtonKrylov.globalize` is a pure trust-region cap, `λ = min(1, capfraction(S, s, TRR))`; the Armijo backtracking and the ρ_TR radius update were removed in a9e03af (19 Nov) and the globalisation docstring (lines ~559–575) still describes them (stale). `TRR` is reset to `GLOB.delta0` = 0.5 at the first iteration of every Newton solve and **never changes**. So "the radius doubles at ρ_TR > 1/2" is not what runs; "(a) keep the radius across iterations" is vacuous without a growth rule.

### 42.3 Diagnosis (`C22TRACE`, scratch tree c22_diag; per iteration: radius, λ_cap, capping component, T(0), T(λ_cap), T(1), ρ_TR, the Armijo λ it would have taken; run `c5_t05` radius 0.5 and `c5_t4` radius 4, restart c5_dA_j23424, 3 steps; `c22sum.py`)
* **Radius 0.5 fails in two stages.** (i) The first attempt (Δt = 3.17 s) takes 25 Newton iterations and does not converge: iteration 1 asks δ ln x = 4 (the box |δ ln x| ≤ 4) for z_H at zones 44–45, then x_H2 at zone 61 (−4); with radius 0.5 λ_cap = 0.125 every iteration, the iterate crawls (ρ_TR 0.98–1.00 on the boundary at iterations 7–25, i.e. exactly the case where the old rule would have doubled the radius) and the 25-iteration limit is reached with T falling only from 17 to 0.44. (ii) Each failure cuts Δt by 4; the F_g step of the tie frame term grows as 1/Δt (size1·Δt = 6.4 at F_g2 zone 50, eq 13) and λ_cap ∝ Δt (λ_cap/Δt = 0.08): Δt 0.05 s: λ_cap 4e-3; 1.2e-5 s: 1e-6 (the 4.6e-7, measure 1.1e6 of C20 is the Δt ≈ 1e-5 attempt); the full step still reduces the merit by 3400 (T(1)/T0 = 2.96e-4 at every attempt below Δt = 0.05 s), the radius refuses it, 25 iterations never converge: 60 attempts, "failure to converge".
* **Radius 4 passes the first attempt (Δt = 3.17 s) in 8 iterations.** Iteration 1 takes the full box step (size 4, λ = 1): with the old J_b its merit **rises** (T(1) = 137 against T0 = 16.7; the Armijo λ would have been 0.125), but the next iterate's own T0 is 1.5, and from there ρ_TR is 0.6–1.0, T falls to 1e-5 and the solve converges. The step passes before the 1/Δt gain develops: at Δt = 3.17 s the F_g measure is ≈ 2 (< 4); radius 4 never has to resolve the slaved mode. It is **not** the F_g measure and not a jump past the slaved-F mode: a measure of 1.1e6 would cap at radius 4 as well (at Δt ≈ 1.6 s, size 8 > 4, radius 4 is capped too and converges in 5 iterations because ρ_TR ≈ 0.9–1.0 and the box step is the only large component).
* So the obstruction at k = 23425 is **the first attempt at radius 0.5 (a log-box crawl of 25 iterations), amplified by the Δt cut into the 1/Δt regime**; a radius that can grow within a solve removes the cause.

### 42.4 Policy study (scratch tree `pol`, env `C22POL`; Δt median; TR/BDF failures; Newton linear solves per step; against dece4e8 = the code of 27faa9e for MG)
Policy (b) = after each Newton step, ρ_TR = (T(0) − T(λ))/(λ(1 − η_lin)T(0)) with the base-J_b merit of §42.2's docstring; ρ_TR > 3/4 sets Δ ← min(4Δ, Δ_max), no boundary condition, no shrinking, reset to 0.5 at each solve; Δ_max = deltamax = 4. (c) = Δ_max 64 for the non-logarithmic measures (the |δ ln x| ≤ 4 box stays). (a) = no reset to delta0 at iteration 1 (carry Δ across solves and attempts), in combination with (b). (d) = F_g measured against c·E_g (mean of the group's two zone energies) instead of the total c·E_r. Each policy changes iterates, not the discrete solution.

| window | dece4e8 | (b) | (b)+(c) | (a)+(b) | (d) |
|---|---|---|---|---|---|
| c5_dA_j23424, 60 | **fails** (60 attempts) | **passes**; 160.5 s; 2/2; 58.5 | **passes**; 265 s; 4/0; 59.5 | **passes**; 173 s; 1/5; 50.4 | fails |
| fp3a1, 40 | 7.87e4 s; 8/0; 43.5 | 5.64e4 (0.72×); 9/0; 43.7 | 5.64e4 (identical to b) | 8.12e4 (1.03×); 9/0; 36.4 | 3.89e4 (0.49×); 11/0; 49.6 |
| S9 (FLUXTIE 0.1,1), 40 | 3.78e4; 6/0; 23.2 | 4.08e4 (1.08×); 10/0; 24.7 | 4.08e4 (identical) | 1.18e4 (0.31×); 10/0; 16.8 | not run |
| S8 MG, 50 | 4.25e5; 3/0; 27.7 | 3.84e5 (0.90×); 7/0; 21.4 | 3.84e5 (identical) | 2.54e5 (0.60×); 8/0; 19.9 | not run |
| S16_tdc, 50 | 234.8; 1/5; 17.0 | 238 (1.01×); 1/4; 16.2 | 238 (1.01×); 1/4; 16.2 | 134 (0.57×); 6/0; 17.0 | not run |

ETOTMON per unit t_sim (S8 / S16_tdc): dece4e8 +2.772e36 / −6.31e39; (b) +2.814e36 / −6.19e39; (a)+(b) +2.98e36 / −4.12e39. (a) alone is the baseline (the radius never changes without (b)); (b)+(c) equals (b) wherever the radius stays below 4 (all four windows; only c5 differs); (c) never matters for the log unknowns. MGTIE at the accepted states stays 0.19–0.32 except a transient 1.7 (g2 zone 51) in c5 under (b)/(c)/(a) at the step that passes k = 23425 (the tie is violated at that step and relaxes: median over steps 0.17).
* **Reading.** (b) unlocks c5 and keeps Δt within 0.72 – 1.08 of dece4e8 (fp3a1 loses 28 %, S8 10 %, S9 and S16_tdc unchanged), and cuts the Newton work at S8 by 23 %. Carrying the radius across solves, (a), is the old "radius 4" failure again (the first iterate of every solve is taken undamped: Δt 0.31, 0.60, 0.57× at S9, S8, S16_tdc) and is rejected. (d) does not unlock c5 (its measure is larger) and halves Δt: dead. No policy beats dece4e8 at every window; (b) is the only standard policy that unlocks c5 without costing more than 28 % anywhere.
* Staged next step if (b) is not wanted: the tie-frame unknown. The 1/Δt gain comes from ∂B/∂m = e_rb/(cΔt) in the TIEFRAME term −dmdt e_rb/c (TitanResidFast.jl:1471, dmdt = −(xmen − xmeo)/Δt). Replacing the mass-coordinate step by the mass flux ṁ = −Δm/Δt (or the velocity u) as the unknown of the tie region makes ∂B/∂ṁ = e_rb/c independent of Δt: the Jacobian columns of `m` there are rescaled by Δt (exact), the residual is unchanged, the Newton step of ṁ is O(1) instead of O(1/Δt), and λ_cap stops scaling with Δt (the 60-attempt spiral cannot start). It changes `update!` (m ← m + Δt·ṁ), the weights of the m rows, the band columns of eq 2 and the NKCHECK listing; not implemented.
* **Recommendation.** Merge 27faa9e (grey F_r measure; MG bit-identical). Do not merge (a) or (c). Policy (b) is a three-line rule (one extra merit evaluation per iteration) that passes c5 at a measured Δt cost of 0.72× at fp3a1: Tom decides whether that cost is acceptable for production MG; the alternative is the Δt-independent tie unknown above. The globalisation docstring should be corrected whichever is chosen.

## 43. The grey → MG start-up rule: one reproducible path from the IC (branch `mgswitch` from popiii-proto 478a3ab; Task C23, Tom's decision 26 Nov)

### 43.1 Why MG cannot start at the IC, and the measure
The optically thin group in the inner zones has c Δt/Δr_1 = 1e7 – 1e13 at the grey states before the core is thick; the trapezoid stage has |R| = 1 for its streaming mode, Σ E_g < 0 is a legal discrete solution (§38). The measure is physical and dimensionless: the zone optical depth of every group in the innermost zones, **Δτ_g,k = χ_g,k ρ_k Δr_k**, with χ_g the extinction the group's flux row uses (`mg_level`, the Rosseland–absorption blend `mg_chif`) from the group record of the held state (after `cpl_prepare!`), k = 1 … 10 from the centre.
**Criterion: min over g and k = 1..10 of Δτ_g,k ≥ 1** (every group optically thick in the inner zones; `mg_start_measure`, `mg_start_check!` in `PopIIIRun.jl`). The threshold is the optical-depth unity of a zone, not a fitted number.

### 43.2 The grey trajectory from the IC (zie3 configuration, `lines 128`, TitanStack image of 478a3ab, run dir `runs/t_mgc23/g3_*`, `g4_*`; segments of 10 steps, then 2; probe = `MGSTART=probe`)
| step | log n_c | ρ_c [g cm⁻³] | T_c [K] | min Δτ (group) | criterion | MG start-up (reference code, `mgt.sh`, 40 steps) |
|---|---|---|---|---|---|---|
| 10 (≈ IC) | 5.8 | 1.9e-18 | 254 | 5.7e-18 (g1) | no | — |
| 100 | | 6.1e-15 | 710 | 3.6e-15 (g1) | no | — |
| 110 | 12 | 1.0e-12 | 1015 | 9.6e-13 | no | **fails**: non-finite J·v in the start-up Newton (2 iterations) |
| 120 | | 3.6e-11 | 1288 | 1.8e-10 | no | **fails**: non-finite J·v (3 iterations) |
| 130 / 140 | | 2.2e-9 / 4.2e-9 | 1772 / 1836 | 1.1e-7 / 4.1e-7 | no | — |
| 150 | 17.5 | 5.6e-7 | 2662 | 1.0e-3 (g2) | no | **fails**: 1001 iterations, true residual 1.0 |
| 152 | 18.5 | 5.3e-6 | 3374 | 5.5e-2 (g2) | no | **fails**: 1001 iterations, true residual 1.0 |
| **154** | 18.95 | 1.5e-5 | 3786 | **1.44 (g2)** | **yes (first)** | **converges (236 iterations, true residual 5.6e-3); 40 steps accepted** |
| 156 | | 6.2e-5 | 4719 | 3.2e2 | yes | — (52 table zones) |
| 160 | | 7.9e-4 | 8434 | 7.8e6 | yes | — |
| 4000 (zie3 S1), fp3a1, S8, zie1 S4, S6_auto1 | | | 1.1e5 … 1.4e8 | 1.5e11, 1.5e11, 1.6e11, 7e11, 1.2e8 | yes | known to run (§26, §41) |
**Bracket: false at step 152 (t = 2.386006e5 yr, ρ_c 5.3e-6, T_c 3374 K), first true at step 154 (ρ_c 1.5e-5, T_c 3786 K; no table zone yet, so no protostar mass is defined).** The limiting group is g2 (the optical H⁻ group) at zone 2; the deep interior jumps to Δτ ≥ 3e2 when the first zones switch to the table EOS (step 156). The measure rises 1e-3 → 5e-2 → 1.4 over steps 150, 152, 154, so the margin at the firing state is the factor 1.44 above 1 and **a factor 18 (steps 152) and 1e3 (step 150) below it at the states where MG fails**: the threshold sits where the MG start-up goes from "does not converge" to "converges" (236 iterations; later states converge much faster). Because the first firing is only 1.44 above the threshold, MG at that state is slow to start (236 iterations, against 8–14 at fp3a1/S9).

### 43.3 Verification at the switch (the new path)
* **40 MG steps from the firing state** (reference code, `m_g4_2`): 40 accepted, Δt median 1.7e4 s (min 3.7e3, max 1.2e5), 2 Newton failures and 2 rejected steps in the window, 0 non-finite; all 40 snapshot records have Σ_g E_g > 0 in every zone (min E_g 2.9e-35; `sume.jl`). The core becomes a table interior at steps 160–172 (T_c 5e4 K) without incident.
* **NKCHECK=2 MG at the switch state** (`nkm_sw`, new tree, `MGROUPS=4`, step 154): AD J·v against FD, 2-norm relative 4.49e-8 (ε×1), 4.49e-9 (ε×0.1), 4.52e-7 (ε×10): first-order in ε, i.e. the AD product is exact (the gate value at S6_auto1 is 4.1e-7).
* **Launcher end-to-end** (`iceulrun.sh`, `runs/t_mgc23/ldata/runs/c23`, images of the new tree, SEG = 2, from the grey step-152 checkpoint): probe at 152 exit 3 (Δτ_min 5.5e-2); grey segment to 154; probe exit 0 (1.441); log "SWITCH grey -> MG (MGROUPS=4)"; the next segment runs MGROUPS=4, `MGSWITCH: switch grey -> MG groups at step 154`, start-up 236 iterations (as the reference run), checkpoint with `mgsw` in the aux and the sidecar `m2c_<name>.mgswitch`.
* **Refusal**: `MGROUPS=4 RESTART=<step 152>` stops with "MGSWITCH: the grey state of the restart does not satisfy the MG start criterion (min dtau = 5.507e-02 < 1 …)".
* **Grey gate**: zie3 S8, 50 steps, MGROUPS off: decompressed `tstate` md5 28ccc8c2… identical to 478a3ab (the md5 of §41), DTERR lines identical (`runs/t_mgc23/s8g_{ref,new}`).

### 43.4 Implementation
* **Stack key `MGSTART`** (`popiii_stack.jl`, value `criterion`; documented in the `TitanStack.jl` header; read only at run time inside `mg_start_check!`, so no image is affected). `MGSTART=probe`: print the measure and exit with status 0 (holds) or 3. No other value, no bypass.
* **Hook** (`PopIIIRun.jl`): in `mg_install!` the first step call becomes `cpl_prepare!` → `mg_start_check!()` → `mg_radsolve!()` (only for a start from a state without group fields; a checkpoint with group fields never evaluates it). `mg_start_check!` prints `MGSWITCH:` lines (min Δτ, per group and zone, Δt, c Δt/Δr_1, table zones), refuses (error) when the criterion fails, else records `MGSW` (step, t, min Δτ, threshold, source) in the checkpoint (`aux.mgsw`) and restores it at a restart. MG checkpoints also write `m2c_<name>.mgswitch` (`MGROUPS=<n>`).
* **Segment boundary** (`scripts/popiii_run/iceulrun.sh`): after every grey segment (and for a grey checkpoint given to continue) the launcher runs the probe `MGROUPS=$MGN MGSTART=probe RESTART=<save>` (`MGN`, default 4); on exit 0 it logs the switch and runs this and all later segments with `MGROUPS=$MGN`; an MG checkpoint (sidecar) stays MG. `JLENV_MG`/`DEPOT_MG` select the MG image. The `MGROUPS` code default is unchanged (the convection session flips it separately).
* The probe costs one process start (about 4 min) per grey segment.

### 43.5 Limits
The criterion is evaluated at segment boundaries only (here 2 steps from the first firing); K = 10 zones and threshold 1 were taken from the brief and the optical-depth meaning, not scanned: all states with a protostar have Δτ ≥ 1e8. States between the firing state and the table switch (steps 154–156) start MG slowly (236 iterations at 154); a later boundary is cheaper. Runs and scripts: `runs/t_mgc23` (`g3_*`, `g4_*` grey chain; `p3_*`, `p4_*`, `p5_*` probes; `m_*` reference MG starts; `nkm_sw`; `s8g_*`; `ldata`), scratchpad `c23/`. Nothing pushed.


## 45. The lagged closure is deleted; the MG closure reads the iterate's star light; the MG checkpoint carries its held records (branch `mgexact` from popiii-proto 40b0d5f + trgrow d9a8d4a + mgcov b38f335 + popiii-proto be7f939; Task C25, Tom 29 Nov: "fix both, then flip", "delete the lagged path")

Run dir `runs/t_mgc25` (include path, nodes 2, 3, 5, 7, TAG `_c25`); the findings it builds on are §44 on branch `mgcov` (7741ecd). Nothing pushed.

### 45.1 Item 1: one closure path (commit 01e219b)
`update!` recomputed f, g, h only for `ltran == 0 || VEF_ITER` (TitanCore.jl, old line 398); with `ltran = 1` and no `VEFIMP` the closure was a lagged constant of the residual while the exact J·v lifted it anyway (§44.2a: F_r(101) 0.684 at the val_op03_acc seed). Deleted: `VEFIMP` (accepted as a no-op `VEFIMP=1`, any other value is an error), `TD.VEF_ITER`, `TD.VEF_SPH`, `TD.VEF_BG` and their false branches (the trapezoid static terms of the F_r row and of `mg_rows!`, the un-split outer boundary `E_N`, the numerically integrated CMB), the `sph` argument of `mg_rows!`, the `VEFBGCHK` diagnostic, the `VEFIMP` key of the stack (`popiii_stack.jl`). The closure is recomputed from the iterate in every `update!`; the sphericality-factor rows and the CMB background are unconditional.

**Inventory.** Ran with VEFIMP unset or 0 and now take the single path with no per-driver edit (none of them sets any switch): `val_op03_acc`, `val_op03_henyey`, `val_hii_breakout_rhd`, `landmarks/lm01–lm08`, `gr_domain_test`, `gr_instability_test`. `val_const_mdot` set the three flags itself (lines removed; bit-identical). `optionA_full_verify` loads no TitanCore (microphysics only): unaffected. The TITAN-Fortran comparison drivers (`phase3_run`, `phase5_check`, `phase6_run`, `qstar_run`, `TitanResid*.jl` with `ltran = 1` frozen f) compare against the lagged closure by construction and were not run. `scripts/proto/config_grey.env` and `handoff/states/z100nk.env` carry `VEFIMP=1` (no-op).

**Gates** (`gates.sh --include-path --nodes 2,3 --ref f6e8a09`, f6e8a09 = 40b0d5f + trgrow + the NKCHECK diagnostics, i.e. the code before item 1; run `runs/t_mgc25/gates1`): IC 40 steps grey, S16 50 and S8 50: tstate and step lines identical to the reference commit; **zie3 S8 50 steps md5 = 9669007472853bdc54757d1dc57780c3 (the grey reference)**; ETOTMON S16 2.175e-3, S8 5.637e-4 (= reference); **MG fp3a1 40 steps: all 40 snapshots, 30 fields each, bit-identical to the trgrow run `t_mgc22/m_fp_n`** (dt median 7.872e4 s, 8/0 failures); gate 1 NKCHECK 3.034e-10 grey / 4.109e-7 MG. NKCHECK=2 on the val_op03_acc seed (HYDROSTATIC=0, `runs/t_mgc25/op03_new`): F_r(101) **0.684 → 4.7e-10** (ε ×1; 7.5e-10 at ×0.01, 4.8e-6 at ×100); worst F_r row of all zones 4.7e-9 (zone 97).
Smoke tests: `lm01` 6/6 PASS before and after; results changed: SUPC compression 6.519 → 6.480, T_post 4578.9 → 4606.6 K, T_pre/T_post 1.0428 → 1.0380, SUBC T_spike 846.84 → 846.99 K (the sphericality-factor and background rows now apply to the lagged-closure benchmark). `val_const_mdot` (300 steps): identical step line. `val_op03_acc` (NKCHECK seed, above). `optionA`: not affected.

### 45.2 Item 2: the MG closure and the exact J·v read one function of the iterate (commit 7000b70)
**Cause.** `mg_eddfac!` (PopIIIRun.jl, the Float group closure) reads the opacity arrays and the group record `MGVN` that `TM.fill_opac!` wrote inside `update!` (PopIIIMaterial.jl:1072-1100); there `TX.CPLSL[] === nothing`, so `nlo_it` takes the default star-light state (`slon = false`: the zone's group record is built from the grey star light, no group fields) and `mg_eddfac_dual!` (MGRad.jl:547) reads the residual's arrays and `M.gv`, evaluated under the iterate's star light (`sl_sweep!` with the group fields q_g, TitanResidFast.jl:1496; `slon = true`, `mgs = true`). At the NKCHECK state of zie1 S16_tdc (iteration 1, q = 1 everywhere) the grey (χ, κ_E, κ_P) agree, but the group records do not: group 1 at zone 54 χ_g 0.577 (Float) against 2.310 (Dual), κ_E,g at zone 53 0.0155 against 0.0382, tie weight at zone 54 0.090 against 0, h at zone 52 0.092 against 0.019 (dump of the two closures `dbg2dir/float_g*.txt`, `dual_g*.txt`; same E_g, F_g, ρ, T). The tie weight difference 0.839 against 0.619 at zone 55 of §44.3 is the same mismatch: the AD side is the one that matches the residual's own rows (they read the residual's `M.gv`).
**Fix.** The star light of the iterate is part of the opacity input: under MGROUPS `fill_opac!` makes a second pass with `CPLSL`/`CPLMGQ` set to the Float star-light state of the iterate (`mg_float_slstate`: `sl_sweep!` with the group fields, the H₂ closure's LW factor; the same call as the residual's, PopIIIMaterial.jl), so `chifn`, `xken`, `xkpn` and `MGVN` are the iterate's opacities under the iterate's star light. The star-light optical depth keeps the first pass's `chifn` (`slchi()`), which is what the residual's sweep read before; so the star-light state itself is unchanged by the fix. Grey (MGROUPS off) is untouched (bit-identical, §45.1). **This changes the Float residual of the MG runs** (the closure f, h, tie weights and the old-level record `MGVO` are now those of the iterate under its star light), i.e. the discrete solution: the Float side moved to the residual's, because the residual's rows are the definition; the grey path has the same lag in later Newton iterates (the first-iteration q = 1 hides it) and is left as it is because the grey reference md5 is a gate.
**NKCHECK, per-equation min-ε gate (be7f939).** zie1 S6_auto1 MG (`w_nk_s6`): F_g1/2/3/4 **1.54e-3/2.02e-3/1.22e-3/1.13e-3 → 4.7e-5/1.8e-4/1.3e-5/4.5e-7**; w 1.96e-3 at zone 99 (FB kink, FD-limited: falls to 2e-3 only at ε ×1e-4); E_g ≤ 1.2e-8. zie1 S16_tdc MG (`fix1_s16`): the zone-53–55 rows of §44.3 are gone (F_g1(55) 0.146 → below the worst row); worst rows are at the outer interface (zone 101, V-shaped in ε, FD-limited as in §44.2): F_g1 1.6e-4, F_g2 1.5e-3 (best ε ×10; row scale 0.6), F_g3 9.1e-4, F_g4 1.7e-7; w 1.0 at zone 99 (the FB kink rows of §44.2, unchanged). 2-norm unchanged (4.5e-7).
**The four MG windows** (before = trgrow code `t_mgc22/m_*_n`, after = this tree; accepted steps, Δt median, TR/BDF failures, Newton linear solves per step; ETOT = Σ imbalance / Σ throughput):

| window | Δt median [s] | failures TR/BDF | NL solves/step | end T_eff [K] | ETOT |
|---|---|---|---|---|---|
| fp3a1 40 | 7.872e4 → 5.39e4 | 8/0 → 10/0 | 43.5 → 41.2 | 4347 → 4373 | — |
| S9 40 | 3.777e4 → 3.947e5 | 6/0 → 3/0 | 23.2 → 23.2 | 6490 → 6503 | — |
| S8 MG 50 | 4.246e5 → 6.684e5 | 3/0 → 5/0 | 27.7 → 26.9 | 4400 → 4443 | 5.6e-4 → 5.9e-4 |
| S16_tdc 50 | 234.8 → 200.6 | 1/5 → 0/6 | 17.0 → 15.8 | 3896 → 3882 | 5.1e-3 → 4.6e-3 |

All four complete with no `repeat`; T_c identical to 5 digits at fp3a1 and S16_tdc. The MG start-up solve (`mg_radsolve!`) of S8 now ends at a true residual 6e-9 (3.9e-3 before). The per-equation row-wise gate is the convection session's (popiii-proto be7f939); F_g1–4 can leave its known-open list at S6_auto1 and S16_tdc (w stays open: FB kink).

### 45.3 Item 3: restart from a checkpoint (commit af1334f; see the table for what holds)
**Held MG state the step reads from the previous step** and the checkpoint did not carry: `MGVN`/`MGVO` (the converged group opacity records of the new and old level; the restart re-filled them at the final state under the grey star light), the groups' closures `MGFEDD`/`MGHEDD`/`MGTIEW`/`MGGEDDR`/`MGHPLUS`/`MGVEFOK`; the old-level fields and limiter slopes `MGEO/MGFO/MGESO/MGFSO` (recomputed by `mg_newstep!` from the same state, saved in the aux for completeness). All are now in `aux.mg` and restored in `mg_install!` (PopIIIRun.jl), which then skips the re-fill. **Old MG checkpoints without them** (every file of `cklib`): the restart prints a loud `WARNING … not bit-identical` and falls back to the re-fill (an error would make the gate windows, which restart from such files, unusable). Also saved: `H2Lines.LAST` (the last line-transfer call), which had no effect on the grey result below.

**Gate: NOT met.** Uninterrupted run A (40 steps) against restart B from A's checkpoint at step N (20 steps; `CKDUMP`, decompressed tstate md5 at every step, `runs/t_mgc25/rs_*`, tree with the held MG records of this section, include path):

| case | N | step lines (printed digits) | tstate identical |
|---|---|---|---|
| MG, C24 switch case (`t_mgc24/ck23` g4_2, MGROUPS=4) | 174 | identical for the first 4 steps checked (dt, T_c to 5 digits) | 0 of 20 (differs from the first step) |
| MG fp3a1 | 5760 | step 1 identical (dt 2.3855e5 s), **step 2 dt 3.3196e5 against 2.2996e5 s** (the trajectories separate) | 0 of 20 |
| grey zie3 S8 | 32020 | identical (dt, T_c to the printed digits, 8 steps compared) | 0 of 20; fields 1e-3 apart (F_r at the outer interface) after 5 steps |

So carrying `MGVN/MGVO`, the closures and `H2Lines.LAST` is not sufficient, and the grey restart is not bit-identical either (§44.4 had not run the grey control: it is not). The tstate differs at the first step after the restart; the `HELDDUMP`/`ckheld.jl` comparison of A and B after one step (`runs/t_mgc25/ck21.txt`) shows, besides workspaces, differences concentrated in the outermost zones (NLOST, SLDIAG, GASQ, YQB of zones 282–302: 1e-4 – 1e-5, decreasing inward; F_r at the outer interface 5e-4; the held closure arrays HEDD/FXEDD/GXEDD), `TitanResidFast.WTN` and `Trbdf2.TRLAST/ERR0`. The per-step caches of the chemistry (`NLOC`, `NLOQC`, `CPLCACHE`, `LRCACHE`, `CPLCACHEQ`) are reset in `cpl_prepare!` every step already, so they are not the cause. Not found: the remaining state sits in the optically thin outer zones (line transfer / chemistry of the last step, or an input the first residual reads before its first `update!`). Open for the next session: bisect with `HELDDUMP` of A at step N against the restart's state before the first step (a run with `MAXSTEPS=0` writes a tstate that differs only by the restart's own re-initialisation, `r3g_c`: not decisive).

### 45.4 Standing gate and hand-over
* The per-equation min-ε NKCHECK gate is popiii-proto's (be7f939); no gate was added here (coordinator: do not edit `gates.sh`). With item 2, F_g1–4 pass it at S6_auto1 and S16_tdc (≤ 1.5e-3 at the FD-limited outer interface of S16_tdc: F_g2 1.5e-3 at ε ×10, V-shaped; 1.0e-3 would need ε ×30); the MG `w` row stays known-open (FB kink, flat in ε only above 1e-3 at the kink rows).
* Not done: item 3 bit-identity (above); the grey closure has the same first-iteration-hidden star-light lag as MG had (not changed: grey md5 gate).
* Files: logs and dumps in `/zpool/nvme/data/tabel_scratch/titan_popiii/runs/t_mgc25` (`gates1`, `w_*`, `fix1_s16`, `dbg2dir`, `rs_*`, `smoke`, `op03_new`).

## 46. Restart bit-identity (grey and MG) and the grey closure's star-light lag (branch `rsexact` from mgexact 2110fb3 + popiii-proto 6403460, 361e47e; Task C26, Tom 29 Nov: "restart identity is the next fix", "fix it, re-baseline grey")

Run dir `runs/t_rs26` (include path, nodes 2, 3, 5, 7, `C26TAG=1`, scripts `pair.sh`, `cmp.sh`, `nk.sh`, `win.sh`). Nothing pushed.

### 46.1 Item 1: restart bit-identity (commit 1e99d25)
**Method.** Diagnostics (all default off): `HELDDUMP=1` (§45.3) now also walks struct fields and the COMMON blocks; `HELDPRE=<file>` dumps the held state right before the first step of a restart; `HELDPREP=<jstep>` + `HELDPREP_PATH` at the end of the first `cpl_prepare!` of that step; `HELDATT=<n>` + `HELDATT_PATH` at the start of Newton attempt n (`Trbdf2.NEWTHOOK`). `tools/ckheld.jl` compares two dumps. The §45.3 comparison after one step was dominated by consequences. Comparing A (uninterrupted, at the start of step N+1) with B (restart from A's checkpoint) at three points showed: (i) the pre-step state of B equals A's except workspaces and caches; (ii) at the end of `cpl_prepare!` all walked state is equal; (iii) at the start of the first Newton attempt the species initial guess `XSN` of the coupled zones 122–129 (the photosphere, T 2e3–2e4 K) differs by up to 1e-3 relative (x_H⁺ of zone 125), and with it `NLOC`, the opacities and the first residual (1e-5). The Newton start is `cpl_local_all!` (a 2×2 local solve per coupled zone, converged to 1e-4 in ln x, so its result depends on its inputs at the 1e-3 level); a print of the inputs of `cpl_local!` for zone 125 (`CPLLOCDBG`, removed again) showed the difference in the turbulent mixing coefficients `cl, cu` = `TX.tdc_mix_coef(k, dn)`: 2.6e20 and 132 in A, 0 and 0 in B.
**Cause (found, TitanResidFast.jl:907-917).** `tdc_mix_coef` reads the Float64 residual workspace of the *previous residual evaluation* (`WSCACHE[Float64]`: the radii `r`, the geometry `rmu`, the eddy turnover time `tell`) and returns (0, 0) while that workspace does not exist. The initial guess of every step therefore reads a quantity that the step's own first residual has not yet written (the ordering issue of the brief); a restart has no workspace. It changes only Newton's start, but the 2×2 solves stop at 1e-4, and the first-iteration differences of 1e-5 then give different step sequences (dt of the next step differs at 1e-7–1e-6, the outer zones 1e-4).
**Second missing state (PopIIIMaterial.jl:2512).** `cpl_prepare!` takes the neutral hydrogen of the third species slot from `XNKEEP` (what the last `cpl_finish!` solved) when it matches x_H⁺, x_H₂, else from 1 − 2x_H₂ − x_H⁺; the checkpoint did not carry `XNKEEP`, so the restart used the fallback (1e-16 of 1, but relative 1e-5 – 1e-11 in the ionised zones where x_H ~ 1e-5).
**Fix.** The checkpoint carries both: `lag.XNKEEP` (PopIIIRun.jl `matstate`) and the whole Float64 residual workspace `aux.wsc` (`copy` of every array of `WSCACHE[Float64]`), restored by `restart!` into `TX.getws(Float64, ·)` before the first step. **Old checkpoints** (every file of `cklib`, `t_mgc22`–`t_mgc25` and the production runs): `restart!` prints a loud `WARNING … not bit-identical` for each (`XNKEEP`, residual workspace) and falls back to the previous behaviour (no mixing terms in the first Newton start, neutral H rebuilt); a workspace array of another length is an error. The gate windows restart from such files and keep their reference results: the grey zie3 S8 50-step md5 after this commit is 9669007472853bdc54757d1dc57780c3 (unchanged; `runs/t_rs26/s8_i1`).
**Gate** (A: 40 steps from the library checkpoint with `CKDUMP`; B: restart from A's checkpoint at step N, 20 steps; decompressed tstate md5 and step lines of every step; `runs/t_rs26/pair.sh`, `cmp.sh`):

| case | N | steps identical (tstate md5) | before (§45.3, same cases) |
|---|---|---|---|
| grey zie3 S8 (`z19zie3S8`) | 32020 | 20 of 20 | 0 of 20 |
| MG fp3a1 (`fp3a1`, MGROUPS=4) | 5760 | 20 of 20 | 0 of 20 |
| MG, C24 switch case (`t_mgc24/ck23` g4_2, MGROUPS=4) | 174 | 20 of 20 | 0 of 20 |

Also verified on the final tree of 46.2 (grey zie3 S8, `g4`, 20 of 20). Old checkpoints of MG runs: the same two warnings (§45.3's MG-record warning stays).

### 46.2 Item 2: the grey closure reads the iterate's star light (commit: see the hand-over)
**Cause** (the grey counterpart of §45.2). `update!`'s Float closure (f, g, h, tie weights) reads the opacity arrays that `TM.fill_opac!` wrote, and `fill_opac!` evaluated the network zones under the default star-light state (`TX.CPLSL[] === nothing`: q = 1, T_c/T_c0 = 1), while the residual evaluates the same zones under the iterate's star light (`sl_sweep!` from E_r, F_r and the species of the iterate). The lift of the closure into the exact J v (`closure_lift`, CLOSJ) took its opacities from a third place: `material_opac` evaluated again with `CPLSL = nothing` (the lagged state, Dual in ρ, T and the species). The first Newton iteration (q = 1 everywhere) hides the difference; later iterates and the converged state do not.
**Fix** (PopIIIMaterial.jl, TitanResidFast.jl). (i) The second pass of `fill_opac!` that §45.2 added for MGROUPS is generalised: for every COUPLED run with SLIMP `fill_opac!` makes a second pass with `CPLSL` set to the Float star-light state of the iterate (`float_slstate`: `sl_sweep!` at the COMMON arrays and `XSN`; with the group fields and the H₂ closure's LW factor under MGROUPS, as `mg_float_slstate` did, which is deleted); the star-light optical depth stays that of the first pass (`slchi`). (ii) `closure_lift` takes the opacities of the closure from the residual's own arrays (`chifn`, `xkpn` at the iterate under its star light, Duals included); the separate default-star-light sweep (`chiL`/`kpL`, `SLQBUF (:locop)`) and the `CPLSL`/`CPLW` juggling around it are deleted. No switch. MG fp3a1 40 steps: step lines identical to the tree before this commit (dt median 5.39e4 s, 10/0 failures).
**This changes the grey discrete solution** (re-baseline, Tom 29 Nov): the closure and the opacity record of the iterate of every coupled zone with a star-light state different from q = 1. The old checkpoints without the new state still restart as before.
**NKCHECK=2, per-equation min-ε gate, grey** (`runs/t_rs26/nk_before_*`, `nk_after_*`; one first Newton iteration of a restart, `NKCHECKN=1`; worst rows per equation, relative; before = tree of 46.1, after = this commit):

| state | 2-norm before / after | F_r before | F_r after | other rows (after, worst) |
|---|---|---|---|---|
| S6_auto1 | 3.034e-10 / 2.999e-10 | 1.9e-4 z101 | 5.2e-4 z49 | w 6.4e-3 z98 (FB kink, as before), u 1.1e-7, E_r 5.3e-9, T 2.4e-9 |
| zie3 S8 | 3.611e-10 / 3.615e-10 | 5.2e-4 z118 | **2.0e-2 z121** | w 9.8e-1 z288 (FB kink, as before), u 1.2e-5, x_H2 8.2e-9 |
| S16_tdc | 3.072e-10 / 3.072e-10 | 3.6e-5 z101 | **4.8e-3 z54** | w 1.0 z100 (FB kink, as before), rho 8.1e-9 |

**The F_r row got worse at S8 (zone 121, the photosphere) and S16_tdc (zone 54), flat in ε (a defect of the exact product, not FD noise): the gate (1e-3) now fails there.** What was tested: with only the second pass (without the `closure_lift` change) the rows are 3.6e-2 and 4.8e-3; with the `closure_lift` change but the second pass at the default star light (Float side lagged, AD side at the iterate) 5.8e-4 (S8) and 4.2e-1 (S16). So the star-light dependence of the closure is now in both sides, the AD side loses about 2e-2 (S8) of one row of the closure: the lift of the closure outputs uses the 3-point sensitivities of the formal solution (`CSENS`, S_i and Δτ_i of i = m-1..m+1), which cannot carry the dependence of the opacity of every zone on the star light, a non-local function of the iterate (optical depth and E_r, F_r from the photosphere outward); the absolute error at S8 is 2e26 on a row whose neighbours are 1e31 (a small row). Not fixed here: it needs the closure sensitivities beyond three points (or the star light of the closure's zones as a lag-free but local quantity), a solver design decision.
**Windows, 300 steps, grey** (before = tree of 46.1, after = this commit; `runs/t_rs26/w_{before,after}_*`; dt median of the accepted steps, TR/BDF failures, Newton linear solves per step (NKRYLOV count / steps), ETOTMON as Σ imbalance / Σ throughput and as |Σ imbalance| / t_sim [erg/s], end state):

| window | dt median [s] | failures TR/BDF | NL solves/step | ETOT rel; per t_sim | end T_c [K] | T_eff [K] | L_ph [L_sun] | r_ph [R_sun] |
|---|---|---|---|---|---|---|---|---|
| zie3 S8 before | 4.588e5 | 34/0 | 24.8 | 6.9e-4; 2.391e36 | 1.215e5 | 4115 | 1.693e4 | 256 |
| zie3 S8 after | 4.182e5 | 34/0 | 25.65 | 6.9e-4; 2.393e36 | 1.215e5 | 4049 | 1.587e4 | 256 |
| zie1 S16_tdc before | 128.9 | 0/49 | 13.59 | 5.72e-3; 8.40e39 | 1.403e8 | 4097 | 9.12e6 | 5995 |
| zie1 S16_tdc after | 129.7 | 0/51 | 13.64 | 5.70e-3; 8.44e39 | 1.403e8 | 4099 | 9.14e6 | 5995 |
| zie1 S4 (cklib) before | 4.694e5 | 6/53 | 25.36 | 3.95e-3; 1.638e38 | 2.971e5 | 6848 | 1.187e6 | 774 |
| zie1 S4 (cklib) after | 6.226e5 | 0/53 | 28.07 | 3.96e-3; 1.640e38 | 2.972e5 | 6848 | 1.187e6 | 774 |

(L_ph = 4π r_ph² σ T_eff⁴ from the last `light:` line; the windows cover different t_sim because the dt differ.) No window changes qualitatively; S4 loses its 6 TR failures, S8's T_eff 1.6 % lower (4115 → 4049 K).
**New grey reference.** zie3 S8, 50 steps (`RESTART=z19zie3S8 SAVE=sv ETOTMON=1`, tree of this commit, include path): decompressed tstate md5 **3701d06c105e9f15e03a43d1279f1e17** (was 9669007472853bdc54757d1dc57780c3). Files: `/zpool/nvme/data/tabel_scratch/titan_popiii/runs/t_rs26/s8_f/ck/m2c_sv.tstate.gz` (+ `grey_ref_s8_50.tstate.md5`), step lines `s8_f/run.out`, ledger `s8_f/etot.log`. The gate-2 reference (IC 40 steps vs the reference commit) and gate 3's tstate comparison change with it: they compare against a reference commit and need the reference built from a tree with this commit.
**Restart gate on the final grey path:** `g4` (tree of this commit) 20 of 20.

### 46.3 Hand-over (gates are the convection session's; nothing in `gates.sh`, `gates_summary.py` edited here)
* Restart gate (add as gate 6): `runs/t_rs26/pair.sh <tag> <node> zie3 <ckname> <ckdir> <N> [MGROUPS=4]` (run A 40 steps from the library checkpoint with `CKDUMP=N:N+20`; run B restarts from A's `a_k<N>`, 20 steps), then `cmp2.sh <tag> <N>`: the decompressed tstate md5 of A and B at N+1 … N+20 must all agree. Cases: grey `z19zie3S8` N = 32020; MG `fp3a1` N = 5760; MG switch case `g4_2` (`t_mgc24/ck23`) N = 174. About 25–40 min each at 8 threads.
* `GREY_REF_S8_MD5` in `gates_summary.py` becomes 3701d06c105e9f15e03a43d1279f1e17 once this commit is merged.
* NKCHECK gate 1: the grey F_r row fails at S8 and S16_tdc with this commit (46.2); decide: fix the closure sensitivities, or list F_r as known-open for the grey closure.
* Not done / left: the closure sensitivities beyond three points; checkpoints written before this commit restart with the two warnings of 46.1.
