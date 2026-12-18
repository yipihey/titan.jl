# Re-evaluate accepted profiles with the original atomic populations.
# The comparison also freezes Y as an independent sensitivity check.
include("check_hot_thermo.jl")

function write_storage(dir,out,name,start,config,shifted;both=false)
    for bits in (128,192)
        setprecision(BigFloat,bits) do
            path=joinpath(out,"$name-$bits.csv")
            a=sample(start,config,start,shifted || both)
            open(path,"w") do io
                print(io,"step,k,T,rho,mass,gap,change,isotope,ychange,spacing")
                println(io,both ? ",native_gap,shifted_gap" : "")
                for (i,row) in enumerate(eachline(joinpath(dir,"sequence.csv")))
                    i==1 && continue
                    step=start.step+i-1
                    s,c=load_checkpoint(joinpath(dir,"trial-$step.h5"))
                    @assert s.step==step==parse(Int,first(split(row,','))) && s.r==start.r && c==config
                    b=sample(s,c,start,shifted || both)
                    for k in eachindex(a)
                        x,y=a[k],b[k]
                        inc=y.orig-x.orig
                        alt=y.gap-x.gap
                        gap=shifted ? y.gap : y.orig
                        nums=Float64.((y.mass,gap,shifted ? alt : inc,y.isotope-x.isotope,y.ychange,y.ulp))
                        print(io,join((step,k,y.T,y.rho,nums...),','))
                        both && print(io,',',Float64(inc),',',Float64(alt))
                        println(io)
                    end
                    a=b
                end
            end
        end
    end
end

function storage(lit,root,out,dirs)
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
        write_storage(dir,out,name,start,config,name in ("paired","shifted","restored","corrected"))
    end
end

# The two conventions differ by a constant specific energy. Restore it
# before differencing, using the same gas state in both expressions.
function endpoint_gaps(lit,root,data,out,finish)
    pin=joinpath(root,"pin","prefix.sha256")
    _,cfg,_=verified_replay_context(root,pin,finish-1:finish)
    initial=archived_cloud_state(root,cfg,finish-1)
    @assert cfg.hydro.compensated_density && cfg.radiation.compensated_exchange
    replay_tables(lit,cfg)
    mkdir(out)
    for p in (1,2,4)
        folder=mkdir(joinpath(out,string(p)))
        for name in ("original","candidate","factored","restored")
            p==2 && name in ("factored","restored") && continue
            write_storage(joinpath(data,name,string(p)),folder,name,initial,cfg,name=="restored";both=true)
        end
    end
    verify_cloud_inputs(root,pin,finish-1:finish)
end

@assert BLAS.get_num_threads()==Threads.nthreads()==1
if first(ARGS)=="--difference"
    define_reference()
    Base.invokelatest(endpoint_gaps,ARGS[2:5]...,parse(Int,ARGS[6]))
else
    any(d->basename(d) in ("paired","shifted","restored","corrected"),ARGS[4:end]) && define_reference()
    Base.invokelatest(storage,ARGS[1:3]...,ARGS[4:end])
end
