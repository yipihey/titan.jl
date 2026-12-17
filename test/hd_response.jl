# Sensitivity branches of an intact Run 96 checkpoint. Keep all code
# changes local to a single process, including the differentiated residual.
include("../scripts/refine_cloud_step.jl")
include("../scripts/verified_cloud.jl")
include("../scripts/cloud_window_steps.jl")
using LinearAlgebra: BLAS
import Titan.PrimordialNet as Net

function install_response(model)
    root = pkgdir(Titan)
    file = joinpath(root,"src","kinetics","PrimordialNet.jl")
    @assert readchomp(`git -C $root rev-parse HEAD`)=="6607545c565d626c57a2536a90d3b4e5048c1388"
    @assert isempty(readchomp(`git -C $root status --porcelain -- src`))
    @assert Experiment.digest(file)=="a7f9d9e052770017aef2b87ee177415efe5935efee48eb1b8ead4cff19d07898"
    model=="control" && return
    source=read(file,String)
    if model=="association"
        # K_HD = n(H)n(D)/n(HD). Make only its collisional inverse
        # agree with the neutral exchange ratio k54/k55.
        method="_deuterium_rates"
        old="_xexp(lnK_HD, nHD)"
        new="_xexp(eqk.lnK_H2 + log(hd_k55(T)/hd_k54(T)), nHD)"
    elseif model=="shared"
        # Impose the same ratio also in the H- and LW inverses. Keep
        # the split exponential in the photon term to avoid overflow.
        method="_molecular_intermediates"
        old="lnK_HD_noexp = eqk.lnK_H2_noexp"
        new=old*" + log(hd_k55(T)/hd_k54(T)) + (D0_HD_ERG-D0_H2_ERG)/kT"
    else
        error("Unknown sensitivity branch")
    end
    signature="@inline function $method("
    @assert count(signature,source)==count(old,source)==1
    start=first(findfirst(signature,source))
    body=source[start:last(findnext("\nend\n",source,start))]
    @assert count(old,body)==1
    Base.include_string(Net,replace(body,old=>new),file)
end

function replay(lit,root,out,model)
    @assert Threads.nthreads()==BLAS.get_num_threads()==1
    pin=joinpath(root,"pin","prefix.sha256")
    verify_cloud_inputs(root,pin,436,437)
    cfg=Titan.load_config(joinpath(root,"config.toml"))
    bc=Experiment.read_boundary(joinpath(root,"boundary.toml"))
    start=archived_cloud_state(root,cfg,436)
    stop=archived_cloud_state(root,cfg,437)
    @assert maximum(start.T)<2000<stop.T[1] && start.dt_next==stop.dt
    mkdir(out)
    open(joinpath(out,"branch.toml"),"w") do io
        Experiment.TOML.print(io,Dict("model"=>model,"prefix"=>Experiment.digest(pin),
                                      "driver"=>Experiment.digest(@__FILE__)))
    end
    for parts in (1,2,4)
        targets=[Titan.State.clock_after(_clock(start)...,stop.dt*(j/parts)) for j=1:parts]
        @assert last(targets)==_clock(stop)
        dir=mkdir(joinpath(out,string(parts)))
        state=copy(start)
        advance_window(lit,root,dir,state,cfg,bc,targets,i->false;balanced=true)
        @assert state.step==start.step+parts && _clock(state)==_clock(stop)
        @assert isequal(Titan.load_checkpoint(joinpath(dir,"trial-$(state.step).h5")),(state,cfg))
        if parts==1 && model=="control"
            @assert isequal(state,stop)
        end
        println("verified $model $parts")
        flush(stdout)
    end
    verify_cloud_inputs(root,pin,436,437)
end

@assert Base.isprecompiled(Base.PkgId(Titan))
install_response(ARGS[4])
Base.invokelatest(replay,ARGS...)
