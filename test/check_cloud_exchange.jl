# Evaluate the existing neutral and ionic HD exchange pairs at saved states.
# No new balance relation is imposed on either pair.
using Titan
import Titan.PrimordialNet as Net
using Titan.Constants: D0_HD_ERG, D0_H2_ERG, K_BOLTZ
include(joinpath(pkgdir(Titan),"scripts","experiment.jl"))
include("../scripts/cloud_colliders.jl")
include("../scripts/verified_cloud.jl")

function check_exchange(root,history,out)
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
    for (step,history_row) in zip(steps,rows)
        st=archived_cloud_state(root,cfg,step)
        T=st.T[1]
        @assert field(history_row,"zone")==1 && field(history_row,"T_K")==T
        @assert field(history_row,"time_s")==st.time
        @assert 10<=T<=1e4
        (;nH,nH2,nHp,nD,nDp,nHD)=colliders(st,cfg,1)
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
    end
    verify_cloud_inputs(root,pin,steps)
end

length(ARGS)==3 || error("Expected SLICE CENTRAL_CHEMISTRY.csv NEW_OUTPUT.csv")
check_exchange(ARGS...)
