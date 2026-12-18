# Independent inventory check. The solver uses X_i=A_i*Y_i,
# with Y_i expressed in mol/g. Count HD once in each hydrogen isotope.
using Titan, LinearAlgebra
using Titan.Composition: IDX, AA
using Titan.Constants: N_AVOG, M_H, M_D, M_HE
using Titan.Residuals: _line_colliders

function inventory(cfg,k,rho,x,Y)
    d = _line_colliders(cfg,rho,x,Y)
    per_volume = rho*N_AVOG
    h = d.nH+d.nHp+2*d.nH2+d.nHD
    deuterium = d.nD+d.nDp+d.nHD
    helium = d.nHe+d.nHep+d.nHepp
    protons = Y[IDX[:p]]
    deut = Y[IDX[:d]]
    he3,he4 = Y[IDX[:he3]],Y[IDX[:he4]]
    X = protons+2*deut
    @assert min(protons,deut,he3+he4)>0
    @assert d.nH_tot==rho*X/M_H && d.nHe_tot==rho*(3*he3+4*he4)/M_HE
    # Check the chemical complements as well as the conversion into
    # kinetic totals. Allow one ulp per elementary operation, including
    # products to form HD, the complements and the sums of the species.
    for (actual,total) in ((h,d.nH_tot),(deuterium,d.nD_tot),(helium,d.nHe_tot))
        @assert abs(actual-total)<=12*eps(total)
    end
    (;k,rho,protons,deut,he3,he4,sum_AY=dot(Y,AA),
     H=h,D=deuterium,He=helium,
     H_ratio=h/(per_volume*protons),D_ratio=deuterium/(per_volume*deut),
     He_ratio=helium/(per_volume*(he3+he4)),ratio_DH=(deuterium/h)/(deut/protons),
     H_D_mass=(M_H*h+M_D*deuterium)/(rho*X))
end

function count_file(file,out)
    st,cfg = Titan.load_checkpoint(file)
    @assert cfg.microphysics.include_nucnet && cfg.microphysics.include_deuterium
    @assert st.nz==101 && st.step in (706,855) && !ispath(out)
    open(out,"w") do io
        for k in 1:st.nz
            row = inventory(cfg,k,st.rho[k],view(st.x_chem,:,k),view(st.Y_nuc,:,k))
            k==1 && println(io,join(keys(row),","))
            println(io,join(values(row),","))
        end
    end
end

@assert Threads.nthreads()==BLAS.get_num_threads()==1 && length(ARGS)==2
count_file(ARGS...)
