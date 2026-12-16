# Reconstruct both intermediate densities and both H2 formation paths directly
# from native checkpoints. The archived values came from primordial_rhs
# with the original coupled atomic state, gas composition and radiation.
using Titan, HDF5, TOML
import Titan.PrimordialNet as Net
using Titan.Residuals: _chem_comp_from_nuc, planck_group_fracs!
include("../scripts/experiment.jl")
include("../scripts/stream_checkpoint.jl")

const RESTART=joinpath(@__DIR__,"../docs/verification/z19-ion-secant/characteristics/coupled/restart")
const IONS=joinpath(RESTART,"transition/mixed/early292/ions")

function inputs(st,cfg,pt,k,outer)
    rho,T=st.rho[k],st.T[k]
    X,Y,d_over_h,_=_chem_comp_from_nuc(Float64,rho,cfg,view(st.Y_nuc,:,k))
    d=Net.species_densities(rho,X,Y,st.x_chem[1:4,k]...;
        xDp=st.x_chem[5,k],xHD=st.x_chem[6,k],include_D=true,d_over_h)
    b=zeros(pt.ng)
    planck_group_fracs!(b,T,pt.ng,cfg.radiation.edges_ev)
    (;T,rho,d,E=view(st.E,:,k),b,pt,interval=(st.dt,outer,st.r[k+1]-st.r[k]))
end

function check_trace(x,row)
    (;T,d,E,b,pt)=x
    (;nH2,nH,nHp,nHe,nHep,nHepp,ne)=d
    eq=Net.equilibrium_constants(T,nH2,nH,nHp,nHe,nHep,nHepp,ne)
    a=Net._molecular_intermediates(T,d,nH,ne,eq,E,b,pt,true,Float64)
    @assert (T,nH,nHp,nH2,ne)==(row.T,row.nH,row.nHp,row.nH2,row.ne)
    @assert (a.nHm,a.nH2p,a.R_H2_Hm,a.R_H2_H2p)==(row.nHm,row.nH2p,row.hm,row.ion)
    _,outer,width=x.interval
    q=Net._neutral_h2(T,d,nH,ne,eq,E,pt,outer+d.nH2*width,a.Btot,Float64)
    fr,nx=Net._hd_exchange(T,d.nD,d.nDp,d.nHD,nH,nHp,nH2)
    @assert (q.R_H2_3b_neu,q.R_H2_e,q.R_H2_lw,-fr-nx)==(row.neutral,row.electron,row.lw,row.hd)
    a
end

function replay(f,series)
    contract=mixed_trial_contract(TOML.parsefile(joinpath(RESTART,"contract.toml")),200)
    header,records...=readlines(joinpath(IONS,"tables/species.csv"))
    names=Tuple(Symbol.(split(header,',')))
    @assert length(records)==5800
    for n in 235:292
        (;st,cfg)=native_trial(series,n,contract)
        @assert st.nz==100 && st.ngroups==6 && st.nspecies==6 && cfg.microphysics.include_deuterium
        pt=Net.get_photo_table(st.ngroups,cfg.radiation.edges_ev)
        outer=0.
        for k in st.nz:-1:1
            r=NamedTuple{names}(Tuple(parse.(Float64,split(records[(n-235)*100+k],','))))
            @assert (r.step,r.k)==(n,k)
            x=inputs(st,cfg,pt,k,outer)
            outer+=x.d.nH2*x.interval[3]
            f(n,k,x,check_trace(x,r))
        end
    end
    println("Verified both molecular ion densities and all six H2 production rates in 5800 shells")
end

if abspath(PROGRAM_FILE)==(@__FILE__)
    replay((args...)->nothing,only(ARGS))
end
