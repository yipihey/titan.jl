# Replay the archived time subdivisions, retaining each accepted stage.
# Extra LW solves operate on copies after all physical steps are finished.
include("angle_cloud_step.jl")
using Titan.Constants: C_LIGHT
using Titan.Residuals: idx_E, _resid_ws
using ForwardDiff: value
include("../scripts/stream_lw_block.jl")
include("../scripts/stream_lw_response.jl")

const stages = NamedTuple[]
function observe_stages()
    path=joinpath(pkgdir(Titan),"src","solver","H2Coupling.jl")
    bytes=read(path)
    @assert bytes2hex(sha256(bytes))=="f080bfca4137029618db4932ac0448f2a424352206373e6a31bd80db398f60ce"
    src=String(bytes)
    body=src[first(findfirst("function _solve_stage!(lines::H2Coupling",src)):first(findfirst("_with_budget(::Nothing",src))-1]
    key="status = _finish_ir!("
    @assert count(key,body)==1
    Base.include_string(Titan.Trbdf2,replace(body,key=>"""
        push!(Main.stages,deepcopy((;st,old=coupled,cfg,bc,dt,theta=θ,
            grid=u_grid_prescribed,rows=sink[:residual])))
        """*key),path)
end

function audit_cold(root,lit,out)
    labels=("free-77","split-77-2","split-77-4","split-77-8")
    compare_cloud(root,lit,out,labels...)
    @assert length(stages)==2*(1+2+4+8)
    i=0
    for (level,label) in enumerate(labels)
        dir=joinpath(out,string(level,"-",label))
        for step in 77:76+2^(level-1), theta in (0.5,1.)
            i+=1
            x=stages[i]
            @assert x.st.step+1==step && x.theta==theta
            lw_probe(x,x.cfg,x.bc,i,dir,8,Val(:response))
        end
    end
end

observe_stages()
Base.invokelatest(audit_cold,ARGS...)
