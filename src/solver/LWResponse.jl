# Angular part of the LW energy and face-flux Jacobian. This matrix
# only accelerates the solve. The residual and Jv retain every group.
using ..Constants: A_RAD, titan_pfor
using ..BezierVEF: bezier_eddfac!
using ..MultigroupRad: planck_group_fracs!, vefq
using ..Residuals: _resid_ws, _angular_coefficients, _thin_flux_over_c,
                   _outer_flux_over_c, _radiation_face_energy, _face_work, _face_tie

@noinline function _lw_response_chunk!(response::Matrix{Float64}, w, coeff,
                                       r::Vector{_NKJvDual}, chi0::Vector{_NKJvDual}, source0::Vector{_NKJvDual},
                                       E::Vector{Float64}, wt::Vector{Float64}, donor::Vector{Float64},
                                       I_out_D::_NKJvDual, E_out::Float64, bath::Float64,
                                       n::Int, c1::Int, c2::Int)
    c1 <= c2 || return nothing
    chi = copy(chi0)
    source = copy(source0)
    f,h = similar(chi),similar(r)
    work = similar(r)
    @inbounds for col in c1:c2
        chi[col],source[col] = coeff[col]
        result = bezier_eddfac!(f,h,r,chi,source; I_out=I_out_D,
            inner_reflect=true,outer_reflect=false,spherical=true)
        chi[col],source[col] = chi0[col],source0[col]
        # Geometry, velocity and mass carry zero partials for this seed.
        work[1] = w.Aθ[1]*w.uθ[1]*(f[1]*E[1])
        work[end] = w.Aθ[end]*w.uθ[end]*(f[end]*E[end])
        for j in 2:n
            l = j-1
            q = vefq(f[l],f[j],r[l],r[j],r[j+1],true)
            left = f[l]*E[l]/q
            right = q*f[j]*E[j]
            work[j] = _face_work(w,j,f[l],f[j],left,right,donor[l],wt[l])
            flux = w.Aθ[j]*((1-wt[l])*(right-left)-wt[l]*_thin_flux_over_c(h[j],E[l],E[j]))
            response[n+j,col] = partials(flux,1)
        end
        for k in 1:n
            response[k,col] = partials(work[k+1]-work[k],1)
        end
        boundary = -C_LIGHT*_outer_flux_over_c(result.g_out,E_out,bath)
        response[end,col] = partials(boundary,1)
    end
    return nothing
end

function _lw_response(nk,st,old,sc,cfg,bc,L,dt,θ,grid)
    # The optional path covers a fixed sphere with a reflecting origin
    # and the same isotropic background used by the angular sweep.
    bc.rad_inner === :reflect && bc.rad_outer === :cmb ||
        throw(ArgumentError("LW response requires a reflecting centre and CMB exterior"))
    g = 3
    n = st.nz
    D = _NKJvDual
    # Upstream of the angular sweep the material coefficients depend
    # locally on E_g. One directional evaluation seeds all these partials.
    fill!(nk.δd_jv, zero(D))
    for k in 1:n
        nk.δd_jv[(k-1)*L.neqn+idx_E(L,g)] = D(0., ForwardDiff.Partials((1.,)))
    end
    residual!(nk.Rd_jv,nk.δd_jv,st,old,sc,cfg,bc,L,dt,θ;
              u_grid_prescribed=grid,freeze_nonlocal=true,lresp_mode=3)
    w = _resid_ws(D,n,L.ng,L.ns,st.nnuc)
    coeff = [_angular_coefficients(w.dθ[k],w.Tθ[k],w.Eθ[g,k],w.chi_m[g,k],
              w.kap_P[g,k],w.emiss[g,k],w.sig_s_m[g,k],nothing) for k in 1:n]
    cmb = bc.T_rad_outer >= 0 ? bc.T_rad_outer : cfg.radiation.t_cmb
    bath = cmb > 0 ? A_RAD*cmb^4 * planck_group_fracs!(
        zeros(L.ng),cmb,L.ng,cfg.radiation.edges_ev)[g] : 0.
    radii, centres = value.(w.rθ), value.(w.rcθ)
    r = D.(radii)
    chi0 = D.(value.(first.(coeff)))
    source0 = D.(value.(last.(coeff)))
    E = value.(w.Eθ[g,:])
    # Remove the energy seeds for the local donor and opacity terms.
    # The local preconditioner already contains their derivatives.
    wt = [value(_face_tie(w,g,j,cfg.radiation)) for j in 2:n]
    donor = [_radiation_face_energy(E,radii,centres,value(w.uθ[j]),j,n) for j in 2:n]
    I_out_D = D(bath*C_LIGHT/(4π))
    E_out = st.E[g,n]
    response = zeros(2n+1,n)
    nw = min(n, max(cfg.solver.nchunks, 1))
    titan_pfor(nw) do tid
        c1 = ((tid - 1) * n) ÷ nw + 1
        c2 = (tid * n) ÷ nw
        _lw_response_chunk!(response, w, coeff, r, chi0, source0, E, wt, donor, I_out_D, E_out, bath, n, c1, c2)
    end
    AngularResponse(g,response)
end
