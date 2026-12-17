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
    peak = 1
    for i in eachindex(rest)
        j = mod1(i,L.neqn)
        val = abs(nk.R_try[i]) / (scale[i]>0 ? scale[i] : 1.) * wf[i]
        val>max(residual,other) && (peak=i)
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
    push!(corrections,(;step=st.step+1,dt,theta,it,alpha,dmax,lw,nonlw,residual,other,
        gmres_total=nk.gmres_total,block=cld(peak,L.neqn),row=mod1(peak,L.neqn)))
end

function install_observer(root; transform=identity)
    file,body = source_function(root,"solver/NewtonKrylov.jl","newton_solve!";
        supported=("a2e0c9d4702e22afa5bc983eeca52ca800cc3e832469c12299a7e31b69c984b7",
                   "1ee9b634beacd23ba899952cb1fb763b973551356c14737204903f22ce25d9f8"))
    marker="copyto!(st, st_try)"
    @assert count(marker,body)==4
    body=replace(body,marker=>"Main.observe(st,st_try,nk,L,cfg,dt,θ,it,w_row,row_mer,trace_x_weight,α,sc_it,dmax_acc)\n"*marker)
    # The crease release uses the previous line search length.
    body=replace(body,r"(α_last, sc_it\)\s+Main.observe\(.*?,trace_x_weight,)α,"=>s"\1α_last,")
    @assert count("trace_x_weight,α_last,sc_it,dmax_acc)",body)==1
    Base.include_string(NK,transform(body),file)
    install_error_trace()
end

function replay(root,lit,out,mode="initial",step="0",cap="Inf")
    nz = Experiment.TOML.parsefile(joinpath(root,"status.toml"))["nz"]
    # A step replay takes the grid directly from the checkpoint.
    @assert mode=="step" || nz in (71,100)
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
    elseif mode=="step"
        # Use the original proposed duration, including retries, unless
        # explicitly testing a different proposal from the same checkpoint.
        i = parse(Int,step)
        path = joinpath(root,"ck","ck_"*lpad(string(i-1),9,'0')*".h5")
        st,cfg = Experiment.load_checkpoint(path)
        @assert st.step==i-1 && cfg==Experiment.load_config(joinpath(root,"config.toml"))
        bc = Experiment.read_boundary(joinpath(root,"boundary.toml"))
        tables = Experiment.H2Inputs.load(lit)
        Experiment.CIAInputs.prepare(lit,cfg,tables)
        lines = Experiment.H2Coupling(tables,nz)
        prob = (;st,cfg,bc)
        Experiment.initialize(out,prob)
        Experiment.run(out,prob,1,5400.,1,1,3.15576e14;lines,dt_cap=parse(Float64,cap))
    else
        error("Expected initial, branch or step")
    end
    for (rows,name) in ((history,"errors"),(corrections,"corrections"))
        for row in rows
            Experiment.append_row(joinpath(out,name*".csv"),row)
        end
    end
end
if abspath(PROGRAM_FILE)==@__FILE__
    install_observer(ARGS[1])
    Base.invokelatest(replay,ARGS...)
end
