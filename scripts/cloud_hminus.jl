# Trace the reverse electron detachment contribution through the trace H- solve.
# Evaluate each checkpoint independently so the initial states remain identical.
include("cloud_energy.jl")
include("verified_cloud.jl")
using Titan.Constants: CHI_HM_ERG, K_BOLTZ
using Titan.Residuals: _chem_comp_from_nuc
using Titan.PrimordialNet: species_densities, equilibrium_constants, k_hm_edetach, k_hm_assoc,
                           I_HP, I_H2, I_HEP, I_HEPP, I_DP, I_HD

function trace_hm(s,cfg,w,sink,k)
    x = view(s.x_chem,:,k)
    rho,T = s.rho[k],s.T[k]
    X,Y,d_over_h,_ = _chem_comp_from_nuc(Float64,rho,cfg,view(w.Yθ,:,k))
    sp = species_densities(rho,X,Y,x[I_HP],x[I_H2],x[I_HEP],x[I_HEPP];
        include_D=true,d_over_h,xDp=x[I_DP],xHD=x[I_HD])
    ne = sink[:ne][k]
    sp.ne==ne && sp.nH_tot==sink[:nH_tot][k] || error("Unexpected elemental composition")
    eq = equilibrium_constants(T,sp.nH2,sp.nH,sp.nHp,sp.nHe,sp.nHep,sp.nHepp,ne)
    rates = sink[:h2_sources][k]
    nHm = sink[:nHm][k]
    forward = k_hm_edetach(T)
    forward>0 || error("Direct reconstruction requires a representable forward rate")
    # Do this in logarithms independently of the production factorization.
    reverse = exp(log(forward)-eq.lnK_Hm)
    input = reverse*sp.nH*ne^2
    assoc = k_hm_assoc(T)*sp.nH*nHm
    net = 0.5*sp.nH_tot*sink[:dxH2_dt][k]
    (;step=s.step,zone=k,T,rho,x2=x[I_H2],nH=sp.nH,nHt=sp.nH_tot,ne,nHm,
      threshold=CHI_HM_ERG/(K_BOLTZ*T),forward,reverse,input,assoc,rates...,net)
end

function track_hm(root,manifest,out,last,k)
    verify_cloud_inputs(root,manifest,1,last)
    st,cfg,bc = Experiment.restore(root)
    L = Experiment.check_layout(st,cfg)
    cfg.microphysics.include_deuterium && st.nspecies==6 && 1<=k<st.nz-1 ||
        error("Expected a six-species interior pair")
    ispath(out) && error("Choose a new output file")
    for step in 1:last
        s,c = load_checkpoint(joinpath(root,@sprintf("ck/ck_%09d.h5",step)))
        c==cfg && s.step==step && s.r==st.r || error("Unexpected state")
        (;w,sink) = gas_endpoint(s,cfg,bc,L,k+1)
        for i in k:k+1
            row = trace_hm(s,cfg,w,sink,i)
            all(isfinite,values(row)) || error("Invalid trace intermediate")
            Experiment.append_row(out,row)
        end
    end
    verify_cloud_inputs(root,manifest,1,last)
end

if abspath(PROGRAM_FILE)==(@__FILE__)
    track_hm(ARGS[1:3]...,parse.(Int,ARGS[4:5])...)
end
