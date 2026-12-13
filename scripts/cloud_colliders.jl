# Recover the same elemental abundances and collider densities as the gas residual.
using Titan.PrimordialNet: species_densities, I_HP, I_H2, I_HEP, I_HEPP, I_DP, I_HD

function colliders(st,cfg,k)
    x = view(st.x_chem,:,k)
    y = view(st.Y_nuc,:,k)
    X,Y,doh,_ = Titan.Residuals._chem_comp_from_nuc(Float64,st.rho[k],cfg,y)
    species_densities(st.rho[k], X,Y,x[I_HP],x[I_H2],x[I_HEP],x[I_HEPP];
                      xDp=x[I_DP],xHD=x[I_HD],include_D=true,d_over_h=doh)
end
