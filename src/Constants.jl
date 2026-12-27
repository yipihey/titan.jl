"""
Single source of truth for all physical and astronomical constants in Titan.jl v2 (CGS).

Harmonizes atomic masses (m_H, m_He), dissociation/ionization potentials, and radiation
constants across EOS, chemical kinetics, opacities, radiation transport, and nuclear burning.
"""
module Constants

using ForwardDiff

# Shared ForwardDiff Dual tags & canonical Layer-2 microphysics Dual widths
struct _NKJvTag end
struct _NKBandTag end
const _BAND_CHUNK  = 25
const _MicroTag    = ForwardDiff.Tag{_NKJvTag,Float64}
const _NKJvDual    = ForwardDiff.Dual{_MicroTag,Float64,1}
const _MicroDual8  = ForwardDiff.Dual{_MicroTag,Float64,8}
const _MicroDual18 = ForwardDiff.Dual{_MicroTag,Float64,18}
const _NKBandDual  = ForwardDiff.Dual{ForwardDiff.Tag{_NKBandTag,Float64},Float64,_BAND_CHUNK}

# Fundamental physical constants (CODATA 2018, CGS)
const C_LIGHT   = 2.99792458e10          # cm s⁻¹
const H_PLANCK  = 6.62607015e-27         # erg s
const H_BAR     = H_PLANCK / (2π)        # erg s
const K_BOLTZ   = 1.380649e-16           # erg K⁻¹
const G_NEWTON  = 6.67430e-8             # cm³ g⁻¹ s⁻²
const E_CHARGE  = 4.80320471257e-10      # esu (statC)
const SIGMA_SB  = 5.670374419e-5         # erg cm⁻² s⁻¹ K⁻⁴
const A_RAD     = 4.0 * SIGMA_SB / C_LIGHT # 7.565733250033928e-15 erg cm⁻³ K⁻⁴
const EV_ERG    = 1.602176634e-12        # erg eV⁻¹
const MEV_ERG   = 1.602176634e-6         # erg MeV⁻¹
const SIGMA_T   = 6.6524587321e-25       # cm² (Thomson cross section)
const A_BOHR    = 5.29177210903e-9       # cm (Bohr radius)

# Particle & atomic masses (g)
const M_E       = 9.1093837015e-28       # electron
const M_P       = 1.67262192369e-24      # proton
const M_N       = 1.67492749804e-24      # neutron
const M_AMU     = 1.66053906660e-24      # atomic mass unit (u)
const N_AVOG    = 6.02214076e23          # mol⁻¹
const M_H       = 1.6735575e-24          # neutral ¹H atom
const M_D       = 3.3444944e-24          # neutral ²H (D) atom
const M_HE      = 6.646477e-24           # neutral ⁴He atom (exact 4.002602 u; NOT 4*M_H)
const M_H2      = 2.0 * M_H              # H₂ molecule (binding mass defect negligible for mass)

# Ionization & dissociation potentials (eV and erg)
const CHI_HM_EV   = 0.754195             # H⁻ electron affinity (Lykke et al. 1991)
const CHI_H_EV    = 13.59843449          # H I ionization potential
const CHI_H2_EV   = 15.42593             # H₂ ionization potential
const CHI_HE1_EV  = 24.58738880          # He I ionization potential
const CHI_HE2_EV  = 54.4177650           # He II ionization potential
const D0_H2_EV    = 4.478007             # H₂ ground-state dissociation energy (Liu et al. 2009)
const D0_H2P_EV   = 2.65066              # H₂⁺ dissociation energy
const D0_HD_EV    = 4.51383              # HD dissociation energy

const CHI_HM_ERG  = CHI_HM_EV  * EV_ERG
const CHI_H_ERG   = CHI_H_EV   * EV_ERG
const CHI_H2_ERG  = CHI_H2_EV  * EV_ERG
const CHI_HE1_ERG = CHI_HE1_EV * EV_ERG
const CHI_HE2_ERG = CHI_HE2_EV * EV_ERG
const D0_H2_ERG   = D0_H2_EV   * EV_ERG
const D0_H2P_ERG  = D0_H2P_EV  * EV_ERG
const D0_HD_ERG   = D0_HD_EV   * EV_ERG

# Astronomical constants (IAU 2015)
const M_SUN     = 1.98847e33             # g
const R_SUN     = 6.957e10               # cm
const L_SUN     = 3.828e33               # erg s⁻¹
const YR_S      = 3.15576e7              # s (Julian year)
const PC_CM     = 3.08567758149e18       # cm
const AU_CM     = 1.495978707e13         # cm

# Default 6-group primordial radiation edges (eV):
# IR (<0.755) | optical (0.755-11.2) | LW (11.2-13.59) | H I (13.59-24.59) | He I (24.59-54.42) | He II (>54.42)
const DEFAULT_MG6_EDGES_EV = (
    0.7551,                        # H⁻ threshold (λ₀ = 1.6419 μm)
    11.2,                          # Lyman-Werner lower edge
    CHI_H_EV * (1.0 - 1.0 / 1600), # H I edge (places dissolved Lyman continuum in ionizing group)
    CHI_HE1_EV,                    # He I ionization edge
    CHI_HE2_EV,                    # He II ionization edge
)

const TITAN_MAX_SLOTS = 128
# Parallel calls can overlap. Lease the preferred slot or use the existing
# task-local buffers (slot 0) when another worker already owns it.
const _leased = [Threads.Atomic{Bool}(false) for _ in 1:TITAN_MAX_SLOTS]

"""Return the current worker's persistent 1-based cache slot (`1..TITAN_MAX_SLOTS`), or `0` if unassigned in external multi-threaded tasks."""
@inline function titan_slot()::Int
    Threads.nthreads() == 1 && return 1
    s = get(task_local_storage(), :titan_slot, 0)::Int
    return (1 <= s <= TITAN_MAX_SLOTS) ? s : 0
end

"""
    titan_pfor(f, n)

Execute `f(i)` for `i in 1:n` across `Threads.nthreads()` workers with persistent per-worker cache
slots `1..nw` (zero Task allocation when `nthreads() == 1`, dynamic atomic work stealing when `nthreads() > 1`,
and transparent exception unwrapping so typed solver errors like `EOSConvergenceError` propagate cleanly).
"""
@inline function titan_pfor(f::F, n::Int) where {F}
    n <= 0 && return nothing
    nt = Threads.nthreads()
    if nt == 1 || n == 1
        @inbounds for i in 1:n
            f(i)
        end
        return nothing
    end
    nw = min(nt, n, TITAN_MAX_SLOTS)
    next_i = Threads.Atomic{Int}(1)
    try
        @sync for w in 1:nw
            Threads.@spawn begin
                acquired = !Threads.atomic_cas!(_leased[$w], false, true)
                try
                    task_local_storage(:titan_slot, acquired ? $w : 0)
                    while true
                        i = Threads.atomic_add!(next_i, 1)
                        i > n && break
                        f(i)
                    end
                catch
                    Threads.atomic_xchg!(next_i, n + 1)
                    rethrow()
                finally
                    acquired && (_leased[$w][] = false)
                end
            end
        end
    catch err
        if err isa CompositeException && !isempty(err.exceptions)
            ex = first(err.exceptions)
            ex isa TaskFailedException && throw(ex.task.result)
            throw(ex)
        elseif err isa TaskFailedException
            throw(err.task.result)
        end
        rethrow()
    end
    return nothing
end

export C_LIGHT, H_PLANCK, H_BAR, K_BOLTZ, G_NEWTON, E_CHARGE, SIGMA_SB, A_RAD,
       EV_ERG, MEV_ERG, SIGMA_T, A_BOHR,
       M_E, M_P, M_N, M_AMU, N_AVOG, M_H, M_D, M_HE, M_H2,
       CHI_HM_EV, CHI_H_EV, CHI_H2_EV, CHI_HE1_EV, CHI_HE2_EV, D0_H2_EV, D0_H2P_EV, D0_HD_EV,
       CHI_HM_ERG, CHI_H_ERG, CHI_H2_ERG, CHI_HE1_ERG, CHI_HE2_ERG, D0_H2_ERG, D0_H2P_ERG, D0_HD_ERG,
       M_SUN, R_SUN, L_SUN, YR_S, PC_CM, AU_CM, DEFAULT_MG6_EDGES_EV,
       TITAN_MAX_SLOTS, titan_slot, titan_pfor,
       _NKJvTag, _NKBandTag, _BAND_CHUNK, _NKJvDual, _NKBandDual

end # module Constants
