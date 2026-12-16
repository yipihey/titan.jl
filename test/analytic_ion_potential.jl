# Free electrons are already an independent Newton variable. In the
# full EOS H⁻ changes the excess potentials only via those electrons.
# We therefore need to retain only H₂⁺ for the singly charged ion sum.
include("common_ion_potential.jl")

reduced(y)=SVector(y[SVector{11}(1:11)]...,y[13])

function analytic_material(x,cols,prior,ref,model,y)
    h,e,m,p,D,dp,hd,he,i,j,T,mp=y
    d=(;nH2=m,nH=h,nHp=p,nHe=he,nHep=i,nHepp=j,nD=D,nDp=dp,nHD=hd)
    eq=Net.helmholtz_constants(T,d,e,mp;log_partition=log(IE.partition(T,model)))
    r=thermal_stage(x,cols,prior,ref,y,t->excitation(t,model),(_...)->eq)
    b=log(mp/r.ions.nH2p)
    (;r...,raw=SVector(r.raw...,b),defects=SVector(r.defects...,b),eq,
      trial_hm=r.ions.nHm,trial_mp=mp)
end

if abspath(PROGRAM_FILE)==(@__FILE__)
    consistency(ARGS...;response=analytic_material,coordinates=reduced)
end
