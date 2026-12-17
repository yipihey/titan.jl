# Offline observer for the two z19 grids. No installed solver files are changed.
using Titan
include(joinpath(pkgdir(Titan),"scripts","experiment.jl"))
include("../scripts/cloud_error_terms.jl")
include("../scripts/cloud_gas_rows.jl")

function track(family::Symbol,k,component,value,weight,scale,before,mid,after)
    args=(k,component,value,weight,scale,before,mid,after)
    invoke(track,NTuple{9,Any},family,args...)
    if family===:E
        invoke(track,NTuple{9,Any},Symbol("E",component),args...)
    end
end

const corrections = NamedTuple[]
const NK = Titan.NewtonKrylov
function observe(st,trial,nk,L,cfg,dt,theta,it,w,scale,trace,alpha,sc,dmax)
    @assert cfg.radiation.edges_ev[2:3]==[11.2,13.58993546844375]
    rest = copy(nk.δ)
    wf = NK._row_weights(trial,L,trace)
    lw = residual = other = 0.0
    for i in eachindex(rest)
        j = mod1(i,L.neqn)
        val = abs(nk.R_try[i]) / (scale[i]>0 ? scale[i] : 1.) * wf[i]
        if j==Titan.Residuals.idx_E(L,3) || j==Titan.Residuals.idx_F(L,3)
            x = alpha*rest[i]
            dx = j==Titan.Residuals.idx_E(L,3) ? abs(NK.posmap(x)-1) : abs(x)
            lw = max(lw,w[i]*dx)
            rest[i] = 0.
            residual = max(residual,val)
        else
            other = max(other,val)
        end
    end
    nonlw = first(NK._measure_step_dmax(st,rest,w,L,trace,alpha,sc))
    @assert max(lw,nonlw)==dmax && isfinite(max(residual,other))
    push!(corrections,(;step=st.step+1,dt,theta,it,alpha,dmax,lw,nonlw,residual,other))
end

function install_observer(root)
    file,body = source_function(root,"solver/NewtonKrylov.jl","newton_solve!";
        supported=("a2e0c9d4702e22afa5bc983eeca52ca800cc3e832469c12299a7e31b69c984b7",))
    marker="copyto!(st, st_try)"
    @assert count(marker,body)==4
    body=replace(body,marker=>"Main.observe(st,st_try,nk,L,cfg,dt,θ,it,w_row,row_mer,trace_x_weight,α,sc_it,dmax_acc)\n"*marker)
    # The crease release uses the previous line search length.
    body=replace(body,r"(α_last, sc_it\)\s+Main.observe\(.*?,trace_x_weight,)α,"=>s"\1α_last,")
    @assert count("trace_x_weight,α_last,sc_it,dmax_acc)",body)==1
    Base.include_string(NK,body,file)
    install_error_trace()
end

function replay(root,lit,out,mode="initial")
    nz = Experiment.TOML.parsefile(joinpath(root,"status.toml"))["nz"]
    @assert nz in (71,100)
    inner = nz==71 ? "53.855921754125774" : "0.03"
    mkdir(out)
    mkdir(joinpath(out,"ck"))
    if mode=="initial"
        Experiment.main(["run",out,"z19",string(nz),"0.005","default",inner,"256","5400",
                         "1","1","3.15576e12",lit,"","true","","1","log","false",
                         "72.48364088190752","true","20000","false","true","secant"])
    elseif mode=="branch"
        Experiment.main(["branch",out,root,string(nz),"-1","default",inner,"256","5400",
                         "1","1","3.15576e13",lit,"","false"])
    else
        error("Expected initial or branch")
    end
    for (rows,name) in ((history,"errors"),(corrections,"corrections"))
        for row in rows
            Experiment.append_row(joinpath(out,name*".csv"),row)
        end
    end
end
install_observer(ARGS[1])
Base.invokelatest(replay,ARGS...)
