# A second initial guess only. Retain the actual time history in each row.
include("ion_tr_cloud.jl")

function ion_inputs(series,n,k;with_neutrons=false)
    base=mixed_trial_contract(TOML.parsefile(joinpath(RESTART,"contract.toml")),200)
    (;st,cfg)=native_trial(series,n,base)
    pt=Net.get_photo_table(st.ngroups,cfg.radiation.edges_ev)
    cols=(0.,0.,0.)
    outer=0.
    for j in st.nz:-1:k+1
        x=inputs(st,cfg,pt,j,outer)
        d=x.d
        cols=cols .+ x.interval[3] .* (d.nH,d.nHe,d.nHep)
        outer+=x.interval[3]*d.nH2
    end
    x=inputs(st,cfg,pt,k,outer)
    if with_neutrons
        _,_,_,nn=_chem_comp_from_nuc(Float64,x.rho,cfg,view(st.Y_nuc,:,k))
        return x,cols,nn
    end
    x,cols
end

function source_cell(series,n,k)
    x,cols=ion_inputs(series,n,k)
    x,cols,local_cell(x,cols,true).initial
end

function probe(series,failed,path;chain=false)
    mkdir(path)
    for line in readlines(failed)[2:end]
        fields=split(line,',')
        n,k,N,i=parse.(Int,fields[1:4])
        @assert i==1 && fields[5]=="no descent"
        x,cols,z=source_cell(series,n,k)
        dt=x.interval[1]/N
        try
            TR.stage(x,cols,z,z,dt,x.E,64eps())
            error("Expected failed ordinary trial")
        catch err
            @assert err isa MI.NoConvergence && err.row==parse(Int,fields[6]) && err.error==parse(Float64,fields[7])
        end
        trial=merge(x,(d=TR.material(x.d,z),interval=(dt,x.interval[2:3]...)))
        input=Cell.residual(trial,cols,TR.ion_pair(z),z[SVector{10}(1:10)];both_endpoints=true)
        production,loss=input.gross.He2
        # Freeze the other partners for one scalar backward Euler update.
        j=(z[10]/dt+production)/(1/dt+loss/z[10])
        guess=setindex(z,j,10)
        if chain
            # For the other guess eliminate He and He²⁺ from the
            # three linear helium balances at frozen coefficients.
            p1,l1=input.gross.He1
            u,v,w,q=p1/z[8],l1/z[9],production/z[9],loss/z[10]
            hi=(z[9]+dt*u*z[8]/(1+dt*u)+dt*q*z[10]/(1+dt*q)) /
               (1+dt*v/(1+dt*u)+dt*w/(1+dt*q))
            he=(z[8]+dt*v*hi)/(1+dt*u)
            j=(z[10]+dt*w*hi)/(1+dt*q)
            guess=setindex(setindex(setindex(z,j,10),hi,9),he,8)
        end
        @assert 0<j<Inf
        key=(;step=n,k,N)
        done=0
        reason=""
        current=z
        for sub in 1:N
            part=try
                TR.stage(x,cols,current,guess,dt,x.E,64eps())
            catch err
                err isa MI.NoConvergence || rethrow()
                reason=err.reason
                break
            end
            stage_record(path,key,sub,part)
            done+=1
            current=guess=part.z
        end
        Experiment.append_row(joinpath(path,"summary.csv"),(;key...,dt,start=z[10],production,loss,seed=j,done,reason))
    end
end

if abspath(PROGRAM_FILE)==(@__FILE__)
    chain=first(ARGS)=="--chain"
    chain && popfirst!(ARGS)
    probe(ARGS...;chain)
end
