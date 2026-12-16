# Replay all unresolved local stages, preserving a separate comparison
# for inputs with no successful steady ion inventory.
include("ion_retry_seed.jl")

# Maximum positive source with loss omitted, at the independently
# integrated partners. This is a diagnostic at one state, not a bound
# over all admissible partners.
function sources(T,r)
    d=r.d
    h=d.nH
    eq=Net.equilibrium_constants(T,d.nH2,h,d.nHp,d.nHe,d.nHep,d.nHepp,d.ne)
    # Sum H⁺ + H₂⁺ + D⁺ so rapid charge exchange cancels before
    # separating production and loss. Keep the isolated H comparison.
    hydrogen=r.gross.H[1]+
        Net.k_hm_mutneut(T)*Net._scx(eq.lnK_H-eq.lnK_Hm,h,h)+
        Net.k_h2p_dr(T)*Net._scx(eq.lnK_H-eq.lnK_H2p,h,h)
    positive=hydrogen+r.gross.D[1]
    isolated=hydrogen+Net.hd_k51(T)*d.nDp*h+Net.hd_k52(T)*d.nDp*d.nH2
    (;positive,isolated,helium=r.gross.He2[1])
end

function refine(path,key,x,cols,z,attempt,N)
    dt=x.interval[1]/N
    old=z
    for i in 1:N
        part=try
            TR.stage(x,cols,old,old,dt,x.E,64eps();retry_from=old)
        catch err
            err isa MI.NoConvergence || rethrow()
            Experiment.append_row(joinpath(path,"failed.csv"),(;key...,N,i,err.reason,err.row,err.error))
            return
        end
        stage_record(path,(;key...,N,i,part.retried),:be,part)
        old=part.z
        if i==N && isnothing(attempt.bdf) && !isnothing(attempt.history)
            history=attempt.history
            src=sources(x.T,part.result)
            Experiment.append_row(joinpath(path,"supply.csv"),(;key...,N,
                dt=TR.C2*x.interval[1],j=history[10],p=history[4]+history[12],dp=history[6],src...))
        end
    end
end

function replay_retries(series,cells,path)
    @assert BLAS.get_num_threads()==Threads.nthreads()==1
    mkdir(path)
    lines=readlines(cells)
    names=Tuple(Symbol.(split(first(lines),',')))
    for line in lines[2:end]
        row=NamedTuple{names}(Tuple(split(line,',')))
        row.status=="resolved" && continue
        n,k=parse.(Int,(row.step,row.k))
        key=(;step=n,k)
        x,cols=ion_inputs(series,n,k)
        d=x.d
        z=if row.status=="setup"
            TR.inventory(d,(nHm=0.,nH2p=0.))
        else
            steady_ion_inventory(x)
        end
        a=TR.attempt(x,cols,z,x.E,x.E;retry=true)
        status=isnothing(a.tr) ? :midpoint : isnothing(a.history) ? :nonpositive :
            isnothing(a.bdf) ? :endpoint : :resolved
        Experiment.append_row(joinpath(path,"cases.csv"),(;key...,status,
            row=isnothing(a.failure) ? "" : a.failure.row,
            d.nH_tot,d.nD_tot,d.nHe_tot,NamedTuple{TR.SPECIES}(Tuple(z))...))
        if !isnothing(a.tr)
            stage_record(path,(;key...,N=0,i=1,a.tr.retried),:midpoint,a.tr)
            Experiment.append_row(joinpath(path,"internal.csv"),(;key...,
                NamedTuple{TR.SPECIES}(Tuple(a.internal))...))
        end
        isnothing(a.bdf) || stage_record(path,(;key...,N=0,i=2,a.bdf.retried),:endpoint,a.bdf)
        for N in (1,2,4,8,16)
            refine(path,key,x,cols,z,a,N)
        end
    end
end
abspath(PROGRAM_FILE)==(@__FILE__) && replay_retries(ARGS...)
