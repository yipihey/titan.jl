# Decompose the existing Rosseland quadrature around the hydrogen edge.
# Only private copies of the quadrature weights are changed.
using Titan.MultigroupOpacity: get_opacity_table, _planck_B_dB_shifted
using Titan.Residuals: _eval_chem_rad_zone
using Titan.Constants: CHI_H_ERG, H_PLANCK

function edge_probe(ws,s,cfg,L)
    edges = cfg.radiation.edges_ev
    inc_D = cfg.microphysics.include_deuterium && L.ns >= 6
    ot = get_opacity_table(L.ng,edges)
    pt = ot.pt
    g = pt.g_hi
    nodes = pt.g_start[g]:pt.g_start[g+1]-1
    threshold = CHI_H_ERG/H_PLANCK
    below = filter(q -> pt.ν_nodes[q]<threshold,nodes)
    above = filter(q -> pt.ν_nodes[q]>=threshold,nodes)
    !isempty(below) && !isempty(above) && isnothing(ot.lw_sub[g]) ||
        error("Expected a group spanning the hydrogen edge without LW subgrid")
    all(q -> iszero(ot.σ_h_bf[1,q]),below) && all(q -> ot.σ_h_bf[1,q]>0,above) ||
        error("Inconsistent ground-state threshold")
    T,rho,r = s.T[1],s.rho[1],s.r[2]
    function extinction(table)
        ans = _eval_chem_rad_zone(Float64,rho,T,r,view(ws.Eθ,:,1),view(ws.xθ,:,1),
            ws.X_z[1],ws.Y_z[1],ws.N_H2_col[1],ws.N_col_H_n[1],ws.N_col_He1_n[1],
            ws.N_col_He2_n[1],ws.cr_trips[1],view(ws.Yθ,:,1),cfg,inc_D,L.ng,L.ns,
            L.ng,true,true,edges,table,pt,false)
        ans[4][g]
    end
    χ = extinction(ot)
    χ == ws.chi_m[g,1] || error("Different unmodified opacity")
    function partial(excluded)
        copy_ot = deepcopy(ot)
        copy_ot.pt.w_dν[excluded] .= 0
        extinction(copy_ot)
    end
    lo,hi = partial(above),partial(below)
    # The current within-band spectrum uses gas T. The exponential
    # shift must use the same reference for both portions of the band.
    weight(q) = last(_planck_B_dB_shifted(pt.ν_nodes[q],pt.ν_nodes[first(nodes)],T))*pt.w_dν[q]
    a,b = sum(weight,below),sum(weight,above)
    ah,bh = a/lo,b/hi
    joined = (a+b)/(ah+bh)
    # Each of the two positive sums uses at most length(nodes)
    # additions. Allow for both summation orders and the divisions.
    abs(joined-χ) <= (4length(nodes)+8)*eps(χ) || error("Harmonic reconstruction failed")
    all(>(0),pt.w_dν[nodes]) || error("Original quadrature weights changed")
    row = (;step=s.step,T_K=T,group=g,n_lo=length(below),n_hi=length(above),
           weight_lo=a/(a+b),inverse_lo=ah/(ah+bh),tau_lo=rho*r*lo,tau_hi=rho*r*hi,
           tau=rho*r*χ,tau_source=rho*r*(ws.kap_P[g,1]+ws.sig_s_m[g,1]),
           tau_abs=rho*r*ws.kap_E[g,1],relative_gap=(joined-χ)/χ)
    all(isfinite,values(row)) || error("Nonfinite split")
    row
end
