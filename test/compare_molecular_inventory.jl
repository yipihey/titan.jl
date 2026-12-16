# Run from the verification checkout with the molecular-inventory Julia project.
include("replay_molecular_ions.jl")
include(joinpath(dirname(Base.active_project()),"scripts/molecular_inventory.jl"))
import .MolecularInventory as MI

function compare(path,series)
    mkdir(path)
    replay(series) do n,k,x,trace
        (;T,d,E,b,pt,interval)=x
        for mode in (:fixed,:coupled)
            try
                t=mode===:fixed ? nothing : interval
                r=MI.solve(T,d,E,b,pt;include_D=true,interval=t)
                a=r.ions
                err=maximum(abs,r.defects)
                @assert err<=64eps()
                m=mode===:fixed ? d.nH2 : r.m
                row=(;step=n,k,mode,T,nH_tot=d.nH_tot,h0=d.nH,e0=d.ne,m0=d.nH2,
                     hm0=trace.nHm,mp0=trace.nH2p,r.h,r.e,m,hm=a.nHm,mp=a.nH2p,r.iter,err,
                     hm_rate=a.R_H2_Hm,mp_rate=a.R_H2_H2p,r.scale)
                Experiment.append_row(joinpath(path,"results.csv"),row)
            catch ex
                if ex isa MI.NoConvergence
                    Experiment.append_row(joinpath(path,"failures.csv"),(;step=n,k,mode,T,ex.reason,ex.error))
                else
                    @error "Failed molecular inventory" n k T d
                    rethrow()
                end
            end
        end
    end
end

if abspath(PROGRAM_FILE)==(@__FILE__)
    compare(ARGS...)
end
