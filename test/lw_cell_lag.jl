# Compare the saved LW field with a one-clock lag at the same gas state.
# These independent cell solves never replace an accepted profile.
include("ion_trbdf2.jl")

# A trace of He²⁺ can require an enormous multiplicative update. For a
# second Newton direction use log(loss + storage) - log(source + history)
# in this row. The original defects determine descent and acceptance.
function log_helium(r,j0,dt)
    prod,loss=r.gross.He2
    lhs=r.d.nHepp/dt+loss
    rhs=prod+j0/dt
    0<lhs<Inf && 0<rhs<Inf || throw(MI.InvalidKineticScale())
    merge(r,(raw=setindex(r.raw,log(lhs/rhs),10),))
end

function retry_helium(x,cols,z,field)
    trial=merge(x,(d=TR.material(x.d,z),E=field))
    prior=TR.ion_pair(z)
    dt=x.interval[1]
    f=y->Cell.residual(trial,cols,prior,y;both_endpoints=true)
    r=MI.invert(y->log_helium(f(y),z[10],dt),z[SVector{10}(1:10)],64eps();polish=true)
    result=merge(r,f(Cell.densities(r.d)))
    @assert MI.magnitude(result)<=64eps()
    (;trial,prior,result,z=TR.inventory(result.d,result.ions))
end

function compare_fields(path,n,k,x,cols,current,lagged)
    d=x.d
    @assert x.pt.g_lw==3 && 0<=current<Inf && 0<=lagged<Inf
    key=(;step=n,k)
    dt=x.interval[1]
    # The original H and charge sums have no stored molecular ions.
    # Start those storage terms at zero and retain all finite rates.
    z=TR.inventory(d,(nHm=0.,nH2p=0.))
    Cell.validate(x,cols,TR.ion_pair(z),64eps())
    Experiment.append_row(joinpath(path,"input.csv"),(;key...,x.T,dt,d.nH_tot,d.nD_tot,d.nHe_tot,
        current,lagged))
    for (mode,energy) in ((:current,current),(:lagged,lagged))
        field=copy(x.E)
        field[3]=energy
        part=try
            TR.stage(x,cols,z,z,dt,field,64eps())
        catch err
            err isa MI.NoConvergence && err.row==10 || rethrow()
            Experiment.append_row(joinpath(path,"failed.csv"),(;key...,mode,err.reason,err.row,defect=err.error))
            retry_helium(x,cols,z,field)
        end
        stage_record(path,key,mode,part)
    end
end

function lag(series,path)
    @assert BLAS.get_num_threads()==Threads.nthreads()==1
    mkdir(path)
    base=mixed_trial_contract(TOML.parsefile(joinpath(RESTART,"contract.toml")),200)
    previous=copy(native_trial(series,234,base).st.E[3,:])
    cols=(0.,0.,0.)
    replay(series) do n,k,x,_
        d=x.d
        k==100 && (cols=(0.,0.,0.))
        compare_fields(path,n,k,x,cols,x.E[3],previous[k])
        previous[k]=x.E[3]
        cols=cols .+ x.interval[3] .* (d.nH,d.nHe,d.nHep)
    end
    # Use the unmodified pre-pulse composition, as for the cloud tests.
    pulse=mkdir(joinpath(path,"pulse"))
    (;x,cols,dt,pulse_lw)=illumination_input(pulse)
    y=merge(x,(interval=(dt,x.interval[2:3]...),))
    compare_fields(pulse,170,99,y,cols,pulse_lw,x.E[3])
end
abspath(PROGRAM_FILE)==(@__FILE__) && lag(ARGS...)
