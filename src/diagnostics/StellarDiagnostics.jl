"""Distinct stellar surfaces. Radii in solar radii, enclosed masses in solar masses."""
module StellarDiagnostics
using ..Constants: M_SUN, R_SUN, YR_S
using ..PrimordialNet: I_H2
using ..Residuals: eval_eos

function sound_speed(st, cfg, k)
    eval_eos(st.rho[k], st.T[k], cfg;
        x_chem = st.nspecies > 0 ? view(st.x_chem, :, k) : nothing,
        Y_nuc = st.nnuc > 0 ? view(st.Y_nuc, :, k) : nothing)[3]
end

"""Legacy contiguous Mach < 0.1 core. Returns M in solar masses, R in cm."""
function core_MR(st, cfg; cs=nothing)
    jstar = 1
    for j in 2:st.nz
        c = cs === nothing ? sound_speed(st, cfg, j-1) : cs[j-1]
        abs(st.u[j]) < 0.1 * c || break
        jstar = j
    end
    return (M=st.m[jstar] / M_SUN, R=st.r[jstar], j=jstar)
end

"""Eulerian ABN02 surface estimator, retaining the original face selection.
The pre-shock face, candidate sonic transition and Mach 0.1 core are distinct.
NaN denotes an unresolved shock. A density-selected surface can exist without one.
"""
function surfaces(st, cfg)
    cs = [sound_speed(st, cfg, k) for k in 1:st.nz]
    core = core_MR(st, cfg; cs)
    sub = 1
    for j in 2:st.nz
        abs(st.u[j]) < 0.25 * max(cs[j-1], cs[j]) && st.rho[j-1] >= 1e-10 || break
        sub = j
    end
    shock = 0
    if st.rho[1] >= 1e-5 && sub >= 2
        for j in sub+1:min(st.nz, sub+6)
            if -st.u[j] >= min(cs[j-1], cs[j])
                shock = j
                break
            end
        end
    end
    atomic = st.rho[1] >= 1e-3 ||
        (st.rho[1] >= 1e-4 && st.nspecies >= I_H2 && st.x_chem[I_H2,1] < 0.25)
    jump = shock > 2 && st.u[shock] - st.u[sub] < -0.5 * min(cs[shock-1], cs[shock])
    formed = atomic && (jump || (st.rho[1] >= 1e-2 && sub >= 3))
    j = formed ? (shock > 2 ? shock-1 : sub) : 1
    resolved = formed && jump
    acc = min(j+2, st.nz)
    mdot = formed ? -4π * st.r[acc]^2 * (0.5 * (st.rho[acc-1]+st.rho[acc])) *
        st.u[acc] * YR_S / M_SUN : NaN
    return (; M_hydrostatic=core.M, R_hydrostatic=core.R/R_SUN,
        j_hydrostatic=core.j, j_surface=j, has_protostar=formed,
        M_surface=formed ? st.m[j]/M_SUN : 0.0, R_surface=formed ? st.r[j]/R_SUN : 0.0,
        R_accretion_shock=resolved ? st.r[shock]/R_SUN : NaN,
        M_enclosed_shock=resolved ? st.m[shock]/M_SUN : NaN, Mdot_surface=mdot)
end
end
