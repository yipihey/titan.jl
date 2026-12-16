# Compare all kinetic sources and directional derivatives across two
# revisions. Vary D abundance to exercise both forms of the D equations.
using Titan, ForwardDiff, StaticArrays
import Titan.PrimordialNet as Net
using Titan.Residuals: planck_group_fracs!

function probe(rho,T,abundance,light,li)
    pt=Net.DEFAULT_PHOTO_MG6
    b=zeros(6)
    planck_group_fracs!(b,T,6,pt.edges_ev)
    E=light*Net.A_RAD*T^4 .* b
    function rhs(t)
        u=exp(t)
        a=Net.primordial_rhs(rho*u,T/u,0.13*u,0.26/u,0.03/u,0.001*u,E .* u,b,pt;
            include_D=true,d_over_h=abundance,xDp=0.02*u,xHD=0.1/u,
            include_Li=li,N_H2_col=1.e15*u,dr=1.e10)
        SVector(a.dx_Hp,a.dx_H2,a.dx_Hep,a.dx_Hepp,a.dx_Dp,a.dx_HD,a.nHm,a.nH2p,a.nLip)
    end
    y=rhs(0.)
    dy=ForwardDiff.derivative(rhs,0.)
    @assert all(isfinite,y) && all(isfinite,dy)
    println(join((rho,T,abundance,light,li,y...,dy...),','))
end

println("rho,T,D_over_H,bath,Li,Hp,H2,Hep,Hepp,Dp,HD,Hm,H2p,Lip,dHp,dH2,dHep,dHepp,dDp,dHD,dHm,dH2p,dLip")
for (rho,T) in ((1.e-22,900.),(1.e-6,3000.),(0.08,50000.)),
    abundance in (0.,1.e-110,2.5e-5), light in (0.,0.37,1.), li in (false,true)
    probe(rho,T,abundance,light,li)
end
