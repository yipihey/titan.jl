"""
TitanMicrophysics — Layer 2 microphysics package for Titan.jl v2:
Implicit-Function-Theorem Dual linear algebra, Fermi-Dirac integrals, unified Free-Energy EOS,
19-isotope nuclear network, thermal neutrinos, non-LTE CR H/He model atom, H₂ rovibrational
kinetics/ALI transfer, primordial chemical network, multigroup/stellar/conductive opacities,
and time-dependent convection (TDC) linear response & implicit mixing.
"""
module TitanMicrophysics

using ForwardDiff
using PrecompileTools
import TitanBase: Constants, Config, Composition, State, IO,
                  BlockSolver, MeshMotion, Gravity, BezierVEF, TimeRays, MultigroupRad

include("../../../src/eos/DualIFT.jl")
include("../../../src/eos/FermiDirac.jl")
include("../../../src/eos/FreeEnergyEOS.jl")
include("../../../src/eos/LteCache.jl")
include("../../../src/kinetics/NucNet.jl")
include("../../../src/kinetics/Neutrinos.jl")
include("../../../src/opacity/HighTOpacity.jl")
include("../../../src/opacity/AtomicData.jl")
include("../../../src/opacity/LyaPressure.jl")
include("../../../src/kinetics/ModelAtom.jl")
include("../../../src/kinetics/H2Levels.jl")
include("../../../src/kinetics/H2Lines.jl")
include("../../../src/kinetics/PrimordialNet.jl")
include("../../../src/opacity/CollisionInduced.jl")
include("../../../src/opacity/MultigroupOpacity.jl")
include("../../../src/convection/TDC.jl")
include("../../../src/convection/LinearResponse.jl")
include("../../../src/convection/Mixing.jl")

export DualIFT, FermiDirac, FreeEnergyEOS, LteCache,
       NucNet, Neutrinos, HighTOpacity, AtomicData, LyaPressure,
       ModelAtom, H2Levels, H2Lines, PrimordialNet, CollisionInduced, MultigroupOpacity,
       TDC, LinearResponse, Mixing

@setup_workload begin
    edges6 = collect(Float64, Constants.DEFAULT_MG6_EDGES_EV)
    pt6 = PrimordialNet.get_photo_table(6, edges6)
    ot6 = MultigroupOpacity.get_opacity_table(6, edges6)
    Y0 = fill(1.0e-30, NucNet.NS)
    Y0[NucNet.I_P] = 0.75
    Y0[NucNet.I_HE4] = 0.25 / 4.0
    @compile_workload begin
        HighTOpacity.load_stellar_table()
        pre_nuc = FreeEnergyEOS.precomp_eos_lte_nuc(1.0e1, 1.0e8, Y0, NucNet.ZZ, NucNet.AA; with_derivs = true)

        for S in (Float64, Constants._NKJvDual, Constants._NKBandDual)
            seed1 = S === Float64 ? 1.0 :
                    S === Constants._NKJvDual ? S(1.0, ForwardDiff.Partials((1.0,))) :
                    S(1.0, Constants._NKBandDual.parameters[3] == 25 ?
                        ForwardDiff.Partials(ntuple(i -> i <= 4 ? 1.0 : 0.0, Val(Constants._BAND_CHUNK))) :
                        ForwardDiff.Partials(ntuple(_ -> 0.0, Val(Constants._BAND_CHUNK))))
            rho_s = convert(S, 1.0e-12) * seed1
            T_s   = convert(S, 6.0e3) * seed1
            E_s   = S[convert(S, 1.0e-10) * seed1 for _ in 1:6]
            b_s   = Vector{S}(undef, 6)
            MultigroupRad.planck_group_fracs!(b_s, T_s, 6, edges6)

            xHp  = convert(S, 1.0e-3) * seed1
            xH2  = convert(S, 1.0e-4) * seed1
            xHep = convert(S, 1.0e-5) * seed1
            xHepp = convert(S, 1.0e-12)
            xDp  = convert(S, 2.5e-8)
            xHD  = convert(S, 1.0e-9)

            sp = PrimordialNet.species_densities(rho_s, convert(S, 0.75), convert(S, 0.25),
                                                 xHp, xH2, xHep, xHepp;
                                                 xDp = xDp, xHD = xHD, include_D = true)
            rhs = PrimordialNet.primordial_rhs(rho_s, T_s, xHp, xH2, xHep, xHepp,
                                               E_s, b_s, pt6;
                                               X = convert(S, 0.75), Y = convert(S, 0.25),
                                               xDp = xDp, xHD = xHD, include_D = true,
                                               N_H2_col = convert(S, 1.0e16), dr = convert(S, 1.0e13))
            χ_c   = Vector{S}(undef, 6)
            κP_c  = Vector{S}(undef, 6)
            κE_c  = Vector{S}(undef, 6)
            em_c  = Vector{S}(undef, 6)
            sig_c = Vector{S}(undef, 6)
            MultigroupOpacity.eval_multigroup_opacity!(χ_c, κP_c, κE_c, em_c,
                                                       rho_s, T_s, E_s, b_s,
                                                       sp.nH, sp.nHp, sp.nH2, sp.nHe, sp.nHep, sp.nHepp,
                                                       sp.ne, rhs.nHm, ot6;
                                                       X = convert(S, 0.75), Y = convert(S, 0.25),
                                                       N_H2_col = convert(S, 1.0e16),
                                                       lnK_Hm1 = rhs.lnK_Hm1,
                                                       cr_trip = rhs.cr_trip,
                                                       sig_s_out = sig_c)
            cr_E = rhs.cr_trip.H.E_exc + rhs.cr_trip.He1.E_exc + rhs.cr_trip.He2.E_exc
            cr_P = rhs.cr_trip.H.P_ub  + rhs.cr_trip.He1.P_ub  + rhs.cr_trip.He2.P_ub
            FreeEnergyEOS.eos_nonlte_dens(rho_s, T_s, sp.nH2, sp.nH, sp.nHp, sp.nHe, sp.nHep, sp.nHepp;
                                          nD = sp.nD, nDp = sp.nDp, nHD = sp.nHD,
                                          cr_E_exc = cr_E, cr_P_ub = cr_P)

            rho_hi = convert(S, 1.0e1) * seed1
            T_hi   = convert(S, 1.0e8) * seed1
            Y_s    = S[convert(S, y) for y in Y0]
            dY_s   = zeros(S, NucNet.NS)
            FreeEnergyEOS.eos_lte_nuc(rho_hi, T_hi, Y_s, NucNet.ZZ, NucNet.AA; precomp = pre_nuc)
            NucNet.network_rates!(dY_s, rho_hi, T_hi, Y_s)
            Neutrinos.eps_nu(rho_hi, T_hi, convert(S, 0.875), convert(S, 0.875))
            HighTOpacity.kappa_cond_comp(rho_hi, T_hi, convert(S, 0.75), convert(S, 0.25), convert(S, 1.0))
        end

        # Release transient slot scratch & runtime file table caches so they are not serialized into pkgimage
        foreach(empty!, LinearResponse._SLOT_LR_WS)
        foreach(empty!, LinearResponse._SLOT_LR_CC_WS)
        foreach(empty!, LinearResponse._SLOT_LR_VBUF)
        ModelAtom.clear_tcache!()
        foreach(empty!, ModelAtom._SLOT_ATOM_WS)
        foreach(empty!, ModelAtom._SLOT_TRIP_RAD_WS)
        foreach(empty!, ModelAtom._SLOT_CR_SUM_RING)
        foreach(empty!, MultigroupOpacity._SLOT_OPAC_SH_WS)
        fill!(MultigroupOpacity._SLOT_OPAC_J1, nothing)
        foreach(empty!, FreeEnergyEOS._SLOT_METAL_LIST_RING)
        foreach(empty!, FreeEnergyEOS._SLOT_METAL_LIN5)
        FreeEnergyEOS._DEFAULT_METAL_SPLINE[] = nothing
        for i in 1:Constants.TITAN_MAX_SLOTS
            FreeEnergyEOS._SLOT_METAL_MEMO[i] = FreeEnergyEOS._MetalFixedMemo()
            FreeEnergyEOS._SLOT_EOS_BASE_MEMO[i] = FreeEnergyEOS._EosBaseMemo()
            PrimordialNet._SLOT_EQK_MEMO[i] = PrimordialNet._EqkMemo()
        end
        empty!(HighTOpacity._TAB_CACHE)
        HighTOpacity._DEFAULT_STELLAR_TAB[] = nothing
    end
end

end # module TitanMicrophysics
