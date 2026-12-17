# One optional diagonal update in all shells. Use the same slope, merit
# and gas checks as the integrated solver. Keep the original recovery
# path if the extra proposal fails. This affects the replay process only.
include("continuum_stage.jl")

function install_trial(;ir=false, recovery=false)
    recovery && !ir && error("Recovery trial requires the infrared update")
    T=Titan.Trbdf2
    function source(name,sha)
        file=joinpath(pkgdir(Titan),"src","solver",name*".jl")
        @assert Experiment.digest(file)==sha
        file,read(file,String)
    end
    file,code=source("ThermalClosure","3781736b3a87e0f8407e20d9e3f8bea76990de595ab46bed8eaad3fd6e7c58dc")
    start=first(findfirst("function _thermal_proposal!",code))
    stop=first(findfirst("function _radiation_residual_sum",code))
    check=first(findfirst("function _correct_thermal_groups!",code))
    original=code[start:stop-1]*code[check:end]
    left=first(findfirst("        # Preserve",original))
    right=first(findfirst("        storage =",original))
    # In recovery mode keep the solver's existing selection of gas rows.
    trial=replace(recovery ? original : original[1:left-1]*original[right:end],
        "_thermal_proposal!"=>"_all_proposal!",
        "_correct_thermal_groups!"=>"_try_all!")
    if ir
        # Keep the two-part IR energy and update angular history only
        # through the usual stage acceptance using the refreshed snapshot.
        marker="root = energy-rows[i]/slope"
        @assert count(marker,trial)==count("for g in 2:L.ng",trial)==1
        branch="""
        if g==1
            W=Base.TwicePrecision{Float64}
            shift=-rows[i]/slope
            relative=abs(shift)/energy
            relative<=room || continue
            result=W(energy,trial.ir_lo[k])+shift
            isfinite(result.hi) && result.hi>0 && result.hi+result.lo==result.hi || continue
            trial.E[g,k],trial.ir_lo[k]=result.hi,result.lo
            change=max(change,relative)
            continue
        end
        """
        trial=replace(trial,"for g in 2:L.ng"=>"for g in 1:L.ng",marker=>branch*marker,
            "copyto!(st.E,trial.E)"=>"copyto!(st.ir_lo,trial.ir_lo)\n    copyto!(st.E,trial.E)")
    end
    Base.include_string(T,trial,file)
    file,code=source("H2Coupling","64a256650ab862d44f89e9093b6725818b023ef0874580ee4bb2d7c995441e06")
    firstline=first(findfirst("function _solve_stage!(lines::H2Coupling",code))
    lastline=last(findnext("\nend\n",code,firstline))
    body=code[firstline:lastline]
    marker="if !_held_gas_closed(sink,L,dt,cfg.solver.newton_tol)"
    @assert count(marker,body)==1
    if recovery
        # Offer the IR correction only inside the existing recovery path.
        # A failed proposal has not touched the state. Keep the ordinary
        # groups 2–6 retry available in that case.
        call="_correct_thermal_groups!(st,coupled,nk,cfg,bc,L,dt,θ,sink,status,check)"
        @assert count(call,body)==1
        candidate=replace(call,"_correct_thermal_groups!"=>"_try_all!")
        hook=candidate*"\n            corrected === nothing && (corrected = "*call*")"
        Base.include_string(T,replace(body,call=>hook),file)
        return
    end
    extra="""
    check = nk.step_check
    optional = check === nothing ? nothing :
        _try_all!(st,coupled,nk,cfg,bc,L,dt,θ,sink,status,check)
    if optional !== nothing
        sink,status = optional
    elseif !_held_gas_closed(sink,L,dt,cfg.solver.newton_tol)
    """
    Base.include_string(T,replace(body,marker=>extra),file)
end

function run_series(lit,root,out)
    for (name,bins,final) in (("free",[1],true),("refine",[1,2],false))
        refine_window(lit,root,joinpath(out,name),425,427,45,bins;control=false,final_only=final,
                      radiation_budget=true,observe_step=save_stage)
    end
end

if abspath(PROGRAM_FILE)==(@__FILE__)
    arm,lit,root,out=ARGS
    @assert arm in ("control","all","ir") && Base.isprecompiled(Base.PkgId(Titan))
    arm!="control" && install_trial(;ir=arm=="ir")
    mkdir(out)
    Base.invokelatest(run_series,lit,root,out)
end
