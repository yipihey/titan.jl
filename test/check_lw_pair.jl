# Standalone sensitivity audit on frozen snapshots. The column test is
# intentionally confined to this process and never advances the state.
abspath(PROGRAM_FILE)==(@__FILE__) || error("Run the LW audit separately")
using HDF5
include("../scripts/cloud_energy.jl")
include("../scripts/verified_cloud.jl")
include("../scripts/replay_tables.jl")
include("../scripts/ir_stream_restart.jl")
include("../scripts/stream_checkpoint.jl")
using Titan.Residuals: idx_E, idx_x
using Titan.PrimordialNet: I_H2
using Titan.AtomicData: h2_lw_shield
import Titan.Residuals: _accum_h2_col!

const clear_column=Ref(false)
function _accum_h2_col!(N::Vector{Float64},r::Vector{Float64},d::Vector{Float64},
                        x::Matrix{Float64},X::Float64,frozen::Bool;Y_nuc=nothing)
    if clear_column[]
        fill!(N,0.)
        return nothing
    end
    signature=Tuple{Vector{T},Vector{T},Vector{T},Matrix{T},Float64,Bool} where T<:Real
    invoke(_accum_h2_col!,signature,N,r,d,x,X,frozen;Y_nuc)
end

function sample(st,cfg,bc,L,clear)
    clear_column[]=clear
    (;w,sink,R)=cloud_snapshot(st,cfg,bc,L)
    column=copy(w.N_H2_col)
    @assert clear ? all(iszero,column) : all(>(0),column)
    rate=getproperty.(sink[:h2_sources],:lw)
    n=0.5 .* sink[:nH_tot] .* w.xθ[I_H2,:]
    exposure=st.dt .* rate ./ n
    rows=reshape(R,L.neqn,:)
    @assert all(isfinite,R) && all(isfinite,exposure)
    (;column,exposure,rate,n,gas=rows[L.it,:],chem=rows[idx_x(L,I_H2),:],
      rad=rows[[idx_E(L,g) for g=1:L.ng],:],line=copy(w.Λ_line),
      absorption=copy(w.kap_E),emission=copy(w.emiss),extinction=copy(w.chi_m))
end

function audit(lit,root,pin,schedule,series,out)
    verify_cloud_inputs(root,pin,0,23)
    _,cfg,bc=Experiment.restore(root;exact_runtime=true)
    replay_tables(lit,cfg)
    contract=stream_contract(root,pin,schedule,128,true)
    contract["format"]="titan-mixed-characteristics-v1"
    contract["ancestor"]="47f28a4151c9428b01c0122694e808020d78a4ead50fab615e5274dcb7f08611"
    for name in ("ir_mixed_trial","ir_mixed_increment","ir_mixed_response","ir_transport_power",
                 "stream_scatter_adaptive","ir_scatter_acceleration","stream_mixed_probe")
        contract["methods"][name*".jl"]=Experiment.digest(joinpath(@__DIR__,"..","scripts",name*".jl"))
    end
    mkdir(out)
    for k in 241:254
        packet=native_trial(series,k,contract)
        st=packet.st
        L=Experiment.check_layout(st,cfg)
        @assert packet.cfg==cfg && L.ng==6 && st.step==k
        a=sample(st,cfg,bc,L,false)
        b=sample(st,cfg,bc,L,true)
        @assert a==sample(st,cfg,bc,L,false) && a.n==b.n
        for i in 1:st.nz
            f=h2_lw_shield(a.column[i],st.T[i])
            @assert isapprox(a.rate[i],f*b.rate[i];rtol=8eps())
        end
        delta,zone=findmax(abs.(b.exposure.-a.exposure))
        changed=count(!iszero,b.chem.-a.chem)
        @assert delta>0
        Experiment.append_row(joinpath(out,"pair.csv"),
            (;step=k,changed,zone,delta,original=a.exposure[zone],clear=b.exposure[zone],
              central=b.exposure[1],gas=maximum(abs,b.gas.-a.gas),
              radiation=maximum(abs,b.rad.-a.rad),line=maximum(abs,b.line.-a.line),
              absorption=maximum(abs,b.absorption.-a.absorption),
              emission=maximum(abs,b.emission.-a.emission),
              extinction=maximum(abs,b.extinction.-a.extinction)))
    end
end

audit(ARGS...)
