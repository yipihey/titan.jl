include("ion_volumes.jl")

function dissolution(T,nc,hm,mp)
    a,b=ion_volumes()
    K_BOLTZ*T*nc*(a*hm+b*mp)
end

function dissolved_constants(model,y)
    h,e,m,p,D,dp,hd,he,i,j,T,hm,mp=y
    d=(;nH2=m,nH=h,nHp=p,nHe=he,nHep=i,nHepp=j,nD=D,nDp=dp,nHD=hd)
    eq=Net.helmholtz_constants(T,d,e,mp;log_partition=log(IE.partition(T,model)))
    nc=e+h+m+he+i+D+hd
    a,b=ion_volumes()
    # Differentiating nc gives s for electrons, H, H₂, He and He⁺.
    # In H and He⁺ ionization this cancels. Li is absent in this gas.
    s=a*hm+b*mp
    u=eq.dμ
    v=(u[1]+s,u[2]+s,u[3],u[4]+s,u[5]+s,u[6],u[7]+s)
    l=a*nc-2s
    q=b*nc-s
    merge(eq,(lnK_H2=eq.lnK_H2-s,lnK_H2_noexp=eq.lnK_H2_noexp-s,
        lnK_Hm=eq.lnK_Hm+l,lnK_Hm_noexp=eq.lnK_Hm_noexp+l,lnK_Hm1_noexp=eq.lnK_Hm1_noexp+l,
        lnK_H2p=eq.lnK_H2p+q,lnK_H2p_noexp=eq.lnK_H2p_noexp+q,
        lnK_He1=eq.lnK_He1-s,lnK_He1_noexp=eq.lnK_He1_noexp-s,
        lnK_He1_1_noexp=eq.lnK_He1_1_noexp-s,
        lnK_Li=eq.lnK_Li-s,lnK_Li_noexp=eq.lnK_Li_noexp-s,dμ=v))
end
