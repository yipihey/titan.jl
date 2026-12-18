# At each accepted time re-evaluate the gas energy with the original
# atomic populations, also holding Y at its initial value as a sensitivity.
include("check_hot_thermo.jl")

function storage(lit,root,out,dirs)
    @assert BLAS.get_num_threads()==Threads.nthreads()==1
    initial,cfg=load_checkpoint(joinpath(root,"ck","ck_000001059.h5"))
    @assert initial.step==1059 && cfg.hydro.compensated_density && cfg.radiation.compensated_exchange
    replay_tables(lit,cfg)
    mkdir(out)
    for dir in dirs
        name=basename(dir)
        source=joinpath(dir,"initial.h5")
        @assert name in ("grid1","grid2","grid4","factored","paired","shifted","restored","corrected")
        @assert isfile(source)==!startswith(name,"grid")
        start,config=isfile(source) ? load_checkpoint(source) : (initial,cfg)
        @assert isequal(start,initial)
        shifted=name in ("paired","shifted","restored","corrected")
        for bits in (128,192)
            setprecision(BigFloat,bits) do
                path=joinpath(out,"$name-$bits.csv")
                a=sample(start,config,start,shifted)
                open(path,"w") do io
                    println(io,"step,k,T,rho,mass,gap,change,isotope,ychange,spacing")
                    for (i,row) in enumerate(eachline(joinpath(dir,"sequence.csv")))
                        i==1 && continue
                        step=start.step+i-1
                        s,c=load_checkpoint(joinpath(dir,"trial-$step.h5"))
                        @assert s.step==step==parse(Int,first(split(row,','))) && s.r==start.r && c==config
                        b=sample(s,c,start,shifted)
                        for k in eachindex(a)
                            x,y=a[k],b[k]
                            nums=Float64.((y.mass,y.gap,y.gap-x.gap,y.isotope-x.isotope,y.ychange,y.ulp))
                            println(io,join((step,k,y.T,y.rho,nums...),','))
                        end
                        a=b
                    end
                end
                println("verified ",name," at ",bits," bits")
                flush(stdout)
            end
        end
    end
end

any(d->basename(d) in ("paired","shifted","restored","corrected"),ARGS[4:end]) && define_reference()
Base.invokelatest(storage,ARGS[1:3]...,ARGS[4:end])
