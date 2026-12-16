# Constitutive-law differences at fixed composition. For a given
# spectrum subtract the trace constants from the full EOS constants.
# Pair interactions are additive in the Helmholtz density at this state.
include("analytic_ion_potential.jl")
using Titan.Constants: M_H, M_E

function shifts(model,t,d,mp)
    m,h,p,he,i,j,e=d.nH2,d.nH,d.nHp,d.nHe,d.nHep,d.nHepp,d.ne
    function difference(coulomb,hs)
        a=Net.helmholtz_constants(t,d,e,mp;log_partition=log(IE.partition(t,model)),coulomb,hs)
        b=Net.equilibrium_constants(t,m,h,p,he,i,j,e;coulomb,hs)
        # Keep the same partition on both sides, including the rotor.
        z=log(Net.Zint_H2p(t)/IE.partition(t,model))
        SVector(a.lnK_Hm-b.lnK_Hm,a.lnK_H2p-(b.lnK_H2p+z),
                b.lnK_H-a.lnK_H,a.lnK_H2-b.lnK_H2)
    end
    base=difference(false,false)
    coul=difference(true,false)-base
    hard=difference(false,true)-base
    delta=difference(true,true)
    # Translational terms in the trace constants use the neutral
    # masses. All four species have matched spin conventions here.
    mass=-1.5 .* SVector(log1p(M_E/M_H),log1p(-M_E/(2*M_H)),0.,0.)
    nc=e+h+m+he+i
    par=Net.DEFAULT_HSPAR
    # Isolate the explicit loss of bound-ion statistical weight.
    # The remaining density derivatives stay in the occupation term.
    gh=nc*par.α_ub_H^3*Net.HI_DATA[1][3]*(Net.CHI_H_ERG/Net.CHI_HM_ERG)^1.5
    gm=nc*par.α_ub_H2^3*Net.V_H2_UNIT*(Net.D0_H2_ERG/Net.D0_H2P_ERG)^1.5
    penalty=SVector(-gh,-gm,0.,0.)
    occupation=base-mass-penalty
    closure=maximum(abs,occupation+mass+penalty+coul+hard-delta)
    # Subtractions involve pre-exponential logarithms of order 100.
    @assert closure<=1024eps()
    (;mass,penalty,occupation,coul,hard,delta)
end

function decompose(levels,results,out)
    models=spectra(levels)
    header,lines...=readlines(results)
    @assert length(lines) in (728,910) && !ispath(out)
    names=Tuple(Symbol.(split(header,',')))
    for line in lines
        r=NamedTuple{names}(Tuple(split(line,',')))
        r.case=="legacy" && continue
        model=only(m for m in models if m.name==Symbol(r.case))
        T,m,h,p,he,i,j,e,mp,D,dp,hd=parse.(Float64,(r.T,r.m,r.h,r.p,r.nHe,r.nHep,r.nHepp,
                                                     r.e,r.mp,r.nD,r.nDp,r.nHD))
        d=(;nH2=m,nH=h,nHp=p,nHe=he,nHep=i,nHepp=j,ne=e,nD=D,nDp=dp,nHD=hd)
        a=shifts(model,T,d,mp)
        for (index,species) in enumerate((:Hm,:H2p,:Hp,:H2))
            record=(;step=parse(Int,r.step),k=parse(Int,r.k),case=model.name,species,
                    map(x->x[index],a)...)
            Experiment.append_row(out,record)
        end
    end
end

if abspath(PROGRAM_FILE)==(@__FILE__)
    decompose(ARGS...)
end
