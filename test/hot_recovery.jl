# Record both proposals when compensated IR recovery tries the fallback.
include("hot_control.jl")

const decisions=NamedTuple[]
const with_ir=Ref(false)

function decision(reason,change)
    push!(decisions,(;call=calls[],with_ir=with_ir[],reason,change))
    nothing
end

function observe_recovery(root)
    supported=("d8ffe336722c7262c18c2d5036866714959dfe8f22e6bb65e0a93f03da792941",)
    method(name)=source_function(root,"solver/ThermalClosure.jl",name;supported)
    file,body=method("_correct_thermal_groups!")
    @assert count("check.combined==before",body)==count("change = _thermal_proposal!",body)==1
    body=replace(body,
        "check.combined==before"=>"Main.measure_gate(st,before,L,dt,θ,tol,:before,0.)\n    check.combined==before",
        "change = _thermal_proposal!"=>"Main.with_ir[]=include_ir\n        change = _thermal_proposal!")
    _,test=method("_check_thermal_trial!")
    @assert count("after[:rad_therm]==",test)==count("copyto!(st.E",test)==1
    reasons=(:size,:mode,:gas,:radiation,:merit,:convection)
    @assert count("return nothing",test)==length(reasons)
    for reason in reasons
        test=replace(test,"return nothing"=>"return Main.decision(:$reason,change)";count=1)
    end
    test=replace(test,
        "after[:rad_therm]=="=>"Main.measure_gate(trial,after,L,dt,θ,tol,:after,change)\n    after[:rad_therm]==",
        "copyto!(st.E"=>"Main.decision(:accepted,change)\n    copyto!(st.E")
    Base.include_string(Titan.Trbdf2,body*"\n"*test,file)
end

@assert Base.isprecompiled(Base.PkgId(Titan))
@assert BLAS.get_num_threads()==Threads.nthreads()==1 && length(ARGS)==4
install_observer(ARGS[2];transform=trace)
observe_recovery(ARGS[2])
Base.invokelatest(control_window,ARGS[1:3]...,parse(Int,ARGS[4]);land=false)
for row in decisions
    Experiment.append_row(joinpath(ARGS[3],"decisions.csv"),row)
end
