# Replay the two schedules using a nonuniform old intensity over each
# half chord. Changes are confined to this process and verified solver.
include("envelope_energy.jl")
include("exchange_ir_window.jl")

if abspath(PROGRAM_FILE)==(@__FILE__)
    @assert Base.isprecompiled(Base.PkgId(Titan))
    lit,root,out,schedule=ARGS
    @assert schedule in ("direct","matched")
    replay,stop=schedule=="direct" ? (joinpath(root,"to270/direct"),251) :
                                     (joinpath(root,"match270"),249)
    HistoryTrial.install("shape")
    Base.invokelatest(refine_window,lit,joinpath(root,"to270/window"),out,244,stop,45,[1];
                      control=false,replay,radiation_budget=true,observe_step=record_gas)
end
