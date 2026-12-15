# Test an incoming restricted root before applying another full Newton
# update. This never changes the initial material solve or the LW test.
using SHA
abspath(PROGRAM_FILE)==(@__FILE__) || error("Use an isolated process")
length(ARGS)==8 || error("Expected TABLES RUN PIN SCHEDULE SERIES OUT STEP SOURCE")
const angular_source=pop!(ARGS)
pushfirst!(ARGS,"--iterate")
const checking_lw=Ref(false)
trial=joinpath(@__DIR__,"cloud_stream_lw_trial.jl")
src=read(trial,String)
@assert bytes2hex(sha256(src))=="d1d214fc2348b17dfafbd603174f388b8ccb439997ae7abe09abfc232adb36c9"
pre,run_tail=split(src,"use_ray_rows!(ARGS[2])")
Base.include_string(Main,replace(pre,
    "abspath(PROGRAM_FILE)==(@__FILE__) || error(\"Use a fresh process\")"=>"",
    "contract[\"trial\"]=Dict(\"iterate\"=>repeat_lw)"=>"identify_certificate!(contract)",
    "after=newton(st,"=>"checking_lw[]=true\n        after=newton(st,",
    "niters+=after.niters"=>"checking_lw[]=false\n        niters+=after.niters"),trial)
include("lw_moment_test.jl")
include("lw_probe_source.jl")

function identify_certificate!(contract)
    contract["trial"]=Dict("iterate"=>true,"incoming"=>true,"source"=>angular_source)
    for f in ("cloud_lw_certificate.jl","lw_moment_test.jl","lw_probe_source.jl")
        contract["methods"][f]=Experiment.digest(joinpath(@__DIR__,f))
    end
end

# Evaluate the full nonlinear residual independently, including constrained
# entries, with the original weights and row scales for this fresh solve.
function incoming_check(st,old,cfg,bc,L,dt,theta,grid,scales,weights,dmax,trueres,admissible)
    raw=Titan.Trbdf2._line_snapshot(st,old,cfg,bc,L,dt,theta,grid)[:residual]
    @assert length(raw)==length(scales)==length(weights)
    norm=0.
    for i in eachindex(raw)
        v=weights[i]*abs(scales[i]>0 ? raw[i]/scales[i] : raw[i])
        norm=max(norm,v)
    end
    tol=cfg.solver.newton_tol
    ok=admissible && max(norm,trueres,dmax)<=tol
    Experiment.append_row(joinpath(folder,"incoming.csv"),
        (;step=st.step+1,solve=count_lw[],theta,dmax,trueres,norm,tol,admissible,ok))
    ok ? max(norm,trueres) : nothing
end

function install_incoming()
    file=joinpath(pkgdir(Titan),"src","solver","NewtonKrylov.jl")
    @assert Experiment.digest(file)=="a2e0c9d4702e22afa5bc983eeca52ca800cc3e832469c12299a7e31b69c984b7"
    text=read(file,String)
    firstbyte=first(findfirst("function newton_solve!",text))
    body=text[firstbyte:last(findnext("\nend\n",text,firstbyte))]
    marker="merit0 = 0.0"
    @assert count(marker,body)==1
    hook="""
    if Main.checking_lw[] && it==1 && !used_reuse && !did_wake_lift
        tested=Main.incoming_check(st,old,cfg,bc,L,dt,θ,u_grid_prescribed,row_mer,
                                   w_row,dmax,trueres,_admissible_convection(st,L,cfg,sc_it,tol))
        if !isnothing(tested)
            return (converged=true,niters=it,dmax=dmax,trueres=tested,ncauchy=ncauchy)
        end
    end
    """
    Base.include_string(Titan.NewtonKrylov,replace(body,marker=>hook*marker),file)
end

install_source(angular_source,ARGS[2])
install_incoming()
Base.include_string(Main,String(run_tail),trial)
