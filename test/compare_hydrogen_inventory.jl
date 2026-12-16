include("compare_molecular_inventory.jl")
include(joinpath(dirname(Base.active_project()),"scripts/hydrogen_inventory.jl"))
import .HydrogenInventory as HI

function study(path,series,steps; driver=replay)
    mkdir(path)
    columns=zeros(3)
    target=readlines(joinpath(IONS,"equilibrium/targets.csv"))[2:end]
    driver(series) do n,k,x,trace
        n in steps || return
        (;T,d,E,b,pt,interval)=x
        dt,outer,width=interval
        k==100 && fill!(columns,0.)
        oldH=columns[1]
        columns .+= width .* (d.nH,d.nHe,d.nHep)
        cols=(oldH,columns[2],columns[3])
        if n>=279
            eq=Net.equilibrium_constants(T,d.nH2,d.nH,d.nHp,d.nHe,d.nHep,d.nHepp,d.ne)
            cr=HI.atom(T,d,E,pt,cols,width,d.nH,d.ne,d.nH2,d.nHp,eq)
            row=split(target[100*(n-279)+k],',')
            @assert (cr.E_exc,cr.P_ub)==Tuple(parse.(Float64,row[end-1:end]))
        end
        for use in (false,true)
            try
                r=HI.solve(x,cols;with_molecules=use)
                err=maximum(abs,r.defects)
                @assert err<=64eps()
                row=(;step=n,k,use,T,dt,d.nH_tot,h0=d.nH,e0=d.ne,m0=d.nH2,p0=d.nHp,
                     r.h,r.e,r.m,r.p,hm=r.ions.nHm,mp=r.ions.nH2p,r.iter,err,
                     r.base,r.molecular,r.proton_scale)
                Experiment.append_row(joinpath(path,"results.csv"),row)
            catch ex
                if ex isa MI.NoConvergence
                    Experiment.append_row(joinpath(path,"failures.csv"),(;step=n,k,use,T,ex.reason,ex.error))
                else
                    @error "Failed hydrogen response" n k T
                    rethrow()
                end
            end
        end
    end
end

if abspath(PROGRAM_FILE)==(@__FILE__)
    study(ARGS[1:2]...,parse.(Int,ARGS[3:end]))
end
