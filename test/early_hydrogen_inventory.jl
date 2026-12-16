# Use every native cloud checkpoint retained directly in the reference
# legs through 200, then the same transition experiment as the hot audit.
include("compare_hydrogen_inventory.jl")
include("../scripts/verified_cloud.jl")

function early(f,args)
    root,pin,series,path=args
    base=TOML.parsefile(joinpath(RESTART,"contract.toml"))
    verify_cloud_inputs(root,pin,0,0)
    @assert Experiment.digest(pin)==base["pin"]
    initial=joinpath(root,"ck/ck_000000000.h5")
    state,cfg=load_checkpoint(initial)
    @assert state.step==0 && state.ngroups==6 && cfg.microphysics.include_deuterium
    pt=Net.get_photo_table(state.ngroups,cfg.radiation.edges_ev)
    step1=split(readlines(joinpath(RESTART,"steps.csv"))[2],',')
    @assert first(step1)=="1"
    locations=Dict{Int,String}()
    for leg in (".","continuation","through96",("through$n" for n in 110:10:200)...)
        dir=joinpath(RESTART,leg)
        for name in readdir(dir)
            m=match(r"^checkpoint-(\d+)$",name)
            isnothing(m) && continue
            n=parse(Int,m.captures[1])
            @assert 0<n<=200 && !haskey(locations,n)
            locations[n]=dir
        end
    end
    mixed=mixed_trial_contract(base,200)
    for n in (0,sort(collect(keys(locations)))...,(201:235)...)
        if n==0
            st=state
            dt=parse(Float64,step1[4])
            digest=Experiment.digest(initial)
        else
            packet=n<=200 ? native_trial(locations[n],n,base) : native_trial(series,n,mixed)
            @assert packet.cfg==cfg && packet.st.step==n
            st=packet.st
            digest=packet.digest
            dt=st.dt
        end
        @assert dt>0 && st.r==state.r
        Experiment.append_row(joinpath(path,"sources.csv"),(;step=n,time=st.time,low=st.time_lo,dt,digest))
        outer=0.
        for k in st.nz:-1:1
            x=inputs(st,cfg,pt,k,outer)
            d=x.d
            width=x.interval[3]
            x=merge(x,(;interval=(dt,outer,width)))
            outer+=d.nH2*width
            Experiment.append_row(joinpath(path,"original.csv"),(;step=n,k,T=x.T,d.nH_tot,
                d.nH,d.nH2,d.nHp,d.ne,d.nHep,d.nHepp,d.nHD,d.nDp))
            f(n,k,x,nothing)
        end
    end
    verify_cloud_inputs(root,pin,0,0)
end

if abspath(PROGRAM_FILE)==(@__FILE__)
    length(ARGS)==4 || error("Expected ROOT PIN SERIES NEW_DIR")
    study(ARGS[4],ARGS,0:235;driver=early)
end
