# Warm local Newton work at matched states. Include evaluation of the
# derivatives actually used by the cell solver, not the replay or I/O.
include("analytic_ion_potential.jl")

function workload(f,y)
    r=f(y)
    J=ForwardDiff.jacobian(t->f(y .* exp.(t)).raw,zero(y))
    update=J \ r.raw
    sum(abs,update)+sum(abs,r.defects)
end

function batch(f,y,count)
    total=0.
    for _ in 1:count
        total+=workload(f,y)
    end
    @assert isfinite(total)
    total
end

function measure(out,n,k,name,f,y,round)
    count=50
    t=@timed batch(f,y,count)
    @assert t.compile_time==0.
    Experiment.append_row(joinpath(out,"timing.csv"),
        (;n,k,name,round,count,seconds=t.time,bytes=t.bytes,gc=t.gctime,t.compile_time))
end

function study(series,levels,source,out)
    mkdir(out)
    models=spectra(levels)
    targets=readlines(joinpath(IONS,"equilibrium/targets.csv"))[2:end]
    eqrows=readlines(joinpath(IONS,"equilibrium/equilibrium.csv"))[2:end]
    data=readlines(source)[2:end]
    @assert length(data)==910
    prior=(nHm=0.,nH2p=0.)
    cols=zeros(3)
    replay(series) do n,k,x,trace
        n in (287,292) || return
        k==100 && fill!(cols,0.)
        d=x.d
        columns=Tuple(cols)
        cols .+= x.interval[3] .* (d.nH,d.nHe,d.nHep)
        (n,k) in ((287,8),(292,1)) || return
        v=split(targets[100*(n-279)+k],',')
        u,nn=parse.(Float64,v[[6,19]])
        ref=(;u,nn)
        j=n==287 ? 2 : 4
        model=models[j]
        cells=split(data[65*(n-279)+5*(13-k)+j],',')
        @assert (n,k,model.name)==(parse(Int,cells[1]),parse(Int,cells[2]),Symbol(cells[3]))
        y=SVector{13}(parse.(Float64,cells[[10,11,12,13,16,17,18,19,20,21,7,14,15]]))
        fa(z)=analytic_material(x,columns,prior,ref,model,z)
        fg(z)=material(x,columns,prior,ref,model,z)
        if n==287
            # Change only the starting temperature in the original repeat.
            line=split(eqrows[130*(n-279)+10*(k-1)+5+j],',')
            @assert line[1:4]==["287","8","original","true"]
            h,p,m,hm,mp,he,i,j2,e=d.nH_tot .* parse.(Float64,line[11:19])
            for fraction in (1.02,1.,0.98)
                start=SVector(h,e,m,p,d.nD,d.nDp,d.nHD,he,i,j2,fraction*parse(Float64,line[8]),hm,mp)
                function attempt(method,fun,guess)
                    try
                        r=MI.invert(fun,guess,64eps())
                        (;n,k,method,fraction,iterations=r.iter,error=maximum(abs,r.defects),T=r.T,p=r.pressure)
                    catch ex
                        ex isa MI.NoConvergence || rethrow()
                        (;n,k,method,fraction,iterations=ex.reason,error=ex.error,T="",p="")
                    end
                end
                for result in (attempt("gradient",fg,start),attempt("analytic",fa,reduced(start)))
                    Experiment.append_row(joinpath(out,"starts.csv"),result)
                end
            end
        end
        batch(fg,y,2)
        batch(fa,reduced(y),2)
        for round in 1:6
            isodd(round) && measure(out,n,k,:gradient,fg,y,round)
            measure(out,n,k,:analytic,fa,reduced(y),round)
            iseven(round) && measure(out,n,k,:gradient,fg,y,round)
        end
    end
end

if abspath(PROGRAM_FILE)==(@__FILE__)
    study(ARGS...)
end
