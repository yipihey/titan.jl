# Apply only the detector, without changing the accepted trajectory.
using HDF5
const rev = "7871c52acaf60874c0d9f63a8e20653c0eec3756"
const detector = read(`git show $rev:src/solver/ErrorControl.jl`, String)
const start = findfirst("@inline function _accretion_shock_pair", detector)
const stop = findnext("\nend\n", detector, last(start))
Base.include_string(Main, replace(detector[first(start):last(stop)], "::SimState"=>""))

function snapshot(root, step, digits)
    file = joinpath(root,"ck","ck_"*lpad(step,digits,'0')*".h5")
    h5open(file,"r") do f
        g = f["state"]
        T = read(g,"T")
        (;nz=length(T),T,r=read(g,"r"),rho=read(g,"rho"),u=read(g,"u"),m=read(g,"m"))
    end
end

function measure(root,other,out)
    counts = Dict{Tuple{String,Int,Int},Int}()
    offsets = Dict{Tuple{String,Int,Int},Int}()
    a = snapshot(root,1619,9)
    step = 1619
    for line in Iterators.drop(eachline(joinpath(root,"step_errors.csv")),1)
        fields = split(line,',')
        i = parse(Int,fields[1])
        i > 5432 && break
        i < 1620 && continue
        fields[6]=="true" || continue
        @assert i==step+1
        b = snapshot(root,i,9)
        k = _accretion_shock_pair(a,b)
        j = parse(Int,fields[8])
        key = (String(fields[7]), parse(Int,fields[9]), k==0 ? -1 : Int(j==k || j==k+1))
        counts[key] = get(counts,key,0)+1
        if k>0 && fields[7] in ("E","T","x")
            offset = (key[1],key[2],j-k)
            offsets[offset] = get(offsets,offset,0)+1
        end
        a,step = b,i
    end
    @assert step==5432 && sum(values(counts))==3813
    open(joinpath(out,"peaks.csv"),"w") do io
        println(io,"family,component,pair_hit,count")
        for key in sort(collect(keys(counts)))
            println(io,join((key...,counts[key]),","))
        end
    end
    open(joinpath(out,"offsets.csv"),"w") do io
        println(io,"family,component,offset,count")
        for key in sort(collect(keys(offsets)))
            println(io,join((key...,offsets[key]),","))
        end
    end
    # Prior-step temperatures are absent at this cadence. A frozen proxy
    # measures the spatial criteria only and cannot prove actual activation.
    open(joinpath(out,"frozen.csv"),"w") do io
        println(io,"step,nz100_zone")
        for i in 275:25:550
            a = snapshot(other,i,7)
            println(io,join((i,_accretion_shock_pair(a,a)),","))
        end
    end
end
measure(ARGS...)
