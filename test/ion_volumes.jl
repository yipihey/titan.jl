import Titan.PrimordialNet as IonNet

# Preserve the multiplication order of the archived trace decomposition.
function ion_penalties(nc,par=IonNet.DEFAULT_HSPAR)
    a=nc*par.α_ub_H^3*IonNet.HI_DATA[1][3]*(IonNet.CHI_H_ERG/IonNet.CHI_HM_ERG)^1.5
    b=nc*par.α_ub_H2^3*IonNet.V_H2_UNIT*(IonNet.D0_H2_ERG/IonNet.D0_H2P_ERG)^1.5
    (a,b)
end

# Linear coefficients in ln K, in cm³.
ion_volumes()=ion_penalties(1.0)
