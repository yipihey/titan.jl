# Evaluate the existing neutral and ionic HD exchange pairs at saved states.
# No new balance relation is imposed on either pair.
using Titan
import Titan.PrimordialNet as Net
using Titan.Constants: D0_HD_ERG, D0_H2_ERG, K_BOLTZ
include(joinpath(pkgdir(Titan),"scripts","experiment.jl"))
include("../scripts/cloud_colliders.jl")
include("../scripts/verified_cloud.jl")
include("../scripts/hd_stationary.jl")

# Freeze the H and electron reservoirs at the saved point. Use the actual
# chemical potential and collider factors for both neutral associations.
function pool_data(T,s)
    (;nH,nH2,nHp,nD,nDp,nHD,nHe,nHep,nHepp,ne)=s
    eq=Net.equilibrium_constants(T,nH2,nH,nHp,nHe,nHep,nHepp,ne)
    for (n,ion,total) in ((nH,nHp,s.nH_tot),(nD,nDp,s.nD_tot))
        limit=1e6*Net._scx(-eq.lnK_H,ion,ne)+1e3*total*exp(-25*(T*1.e-6)^2)
        Net._smooth_min4(n,limit)==n || error("Active molecular limit")
    end
    k=Net.k4_pss(T)
    m=k*nH+(0.125*k)*nH2+Net.k32_ga08(T)*nHe
    K2=exp(eq.lnK_H2)
    KD=exp(eq.lnK_H2_noexp-D0_HD_ERG/(K_BOLTZ*T))
    a,b=Net.hd_k50(T)*nHp,Net.hd_k51(T)*nH
    c,d=Net.hd_k52(T)*nH2,Net.hd_k53(T)*nHp
    e,f=Net.hd_k54(T)*nH2,Net.hd_k55(T)*nH
    u,v=m*nH,m*KD
    pool=hd_stationary(a,b,c,d,e+u,f+v)
    # Net loss of H₂ to exchange equals net dissociation of HD at
    # stationarity. Evaluate it from the smaller association fluxes.
    (;nH,nH2,nHp,nD,nDp,nHD,s.nD_tot,a,b,c,d,e,f,u,v,K2,KD,
      actual_HD=nHD/s.nD_tot,steady_HD=pool.HD,
      current=s.nD_tot*(v*pool.HD-u*pool.D),observed_reverse=v*nHD-u*nD)
end

function check_exchange(root,history,out,pool=nothing)
    # Read the centre rows independently decoded by cloud_chemistry.py.
    header,records...=readlines(history)
    columns=split(header,",")
    field(row,name)=parse(Float64,row[only(findall(==(name),columns))])
    rows=split.(records,",")
    steps=[parse(Int,first(r)) for r in rows]
    @assert !isempty(steps) && all(diff(steps).==1)
    pin=joinpath(root,"pin","prefix.sha256")
    verify_cloud_inputs(root,pin,steps)
    cfg=Titan.load_config(joinpath(root,"config.toml"))
    @assert cfg.microphysics.include_deuterium && !ispath(out)
    @assert isnothing(pool) || (!ispath(pool) && abspath(pool)!=abspath(out))
    for (step,history_row) in zip(steps,rows)
        st=archived_cloud_state(root,cfg,step)
        T=st.T[1]
        @assert field(history_row,"zone")==1 && field(history_row,"T_K")==T
        @assert field(history_row,"time_s")==st.time
        @assert 10<=T<=1e4
        s=colliders(st,cfg,1)
        (;nH,nH2,nHp,nD,nDp,nHD)=s
        ionic,neutral=Net._hd_exchange(T,nD,nDp,nHD,nH,nHp,nH2)
        # The two association constants use the same non-exponential
        # prefactor. At detailed balance their ratio must also follow
        # either exchange route, after eliminating the charged species.
        association=exp((D0_HD_ERG-D0_H2_ERG)/(K_BOLTZ*T))
        direct=Net.hd_k54(T)/Net.hd_k55(T)
        charged=Net.hd_k50(T)*Net.hd_k52(T)/(Net.hd_k51(T)*Net.hd_k53(T))
        row=(;step,T,association,direct,charged,neutral,ionic,h2_exchange=-(neutral+ionic),
             direct_ratio=direct/association,charged_ratio=charged/association)
        @assert all(isfinite,values(row))
        @assert Float64(Float32(row.h2_exchange))==field(history_row,"hd")
        Experiment.append_row(out,row)
        if !isnothing(pool)
            Experiment.append_row(pool,(;step,T,pool_data(T,s)...))
        end
    end
    verify_cloud_inputs(root,pin,steps)
end

length(ARGS) in (3,4) || error("Expected SLICE CENTRAL_CHEMISTRY.csv NEW_OUTPUT.csv [POOL.csv]")
check_exchange(ARGS...)
