# Run unchanged under each project being compared. No gas solve or transfer.
using Titan, Statistics
using Titan.Config: TitanConfig, RadiationConfig
const R = Titan.Residuals

function repeat_setup(args,n)
    sink = Ref{Any}() # force the response object to escape the call
    for _ in 1:n
        sink[] = R._lresp_setup(args...)
    end
    sink[]
end

function measure(cfg, expected)
    ng = cfg.radiation.ngroups
    args = (2.2e-20,7109.,[0.7,3e-6,0.35,0.15,0.7,3e-7],zeros(ng),
            1e10,1e18,1e17,1e15,1e13,cfg,ng,6,true,nothing)
    f = first(repeat_setup(args,1))
    @assert f.cr isa Base.RefValue{Union{Nothing,expected}}
    @assert f.cr[] === nothing && f.cr !== first(repeat_setup(args,1)).cr
    n = 100000
    times = [@elapsed repeat_setup(args,n) for _ in 1:5]
    println((;ng,ns=median(times)*1e9/n,bytes=(@allocated repeat_setup(args,n))/n))
end

measure(Titan.Config.load_config(joinpath(dirname(Base.active_project()),"configs","popiii_default.toml")),
        R.CRTripletSummary{Float64})
edges = [0.7551, 2., 5., 11.2, 13.58993546844375, 24.5873888, 54.417765, 100.]
measure(TitanConfig(radiation=RadiationConfig(ngroups=9,edges_ev=edges)), R.CRTripletResult{Float64})
