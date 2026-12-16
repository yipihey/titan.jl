# At fixed H₂, sample the entire possible range of free atomic H.
# Bisect the charge equation for e across a range covering its physical interval and
# report the smallest sampled hydrogen excess. No root is selected
# for evolution. A finite scan cannot exclude unsampled branches.
include("compare_molecular_inventory.jl")

function charged(x,ratio)
    (;T,d,E,b,pt)=x
    h=ratio*d.nH
    # nHm <= h0-h and nH2p <= (h0-h)/2 at any feasible solution.
    lo=0.
    hi=d.ne+(d.nH-h)/2
    # Bracket a charge-balanced branch also beyond feasible inventory.
    # Extend the upper end by one neutral reservoir so the branch can be
    # followed into positive hydrogen excesses at large h.
    hi+=d.nH
    f(e)=MI.evaluate(T,d,E,b,pt,true,h,e)
    a,bound=f(lo),f(hi)
    if !(a.defects[2]<=0<=bound.defects[2])
        return nothing
    end
    while true
        mid=(lo+hi)/2
        (lo<mid<hi) || break
        if f(mid).defects[2]<0
            lo=mid
        else
            hi=mid
        end
    end
    best=abs(f(lo).defects[2])<=abs(f(hi).defects[2]) ? f(lo) : f(hi)
    @assert abs(best.defects[2])<=64eps()
    best.defects[1]
end

function profile(x,parts)
    candidates=Tuple{Float64,Float64}[]
    for j in 0:parts
        h=j/parts
        gap=charged(x,h)
        isnothing(gap) || push!(candidates,(gap,h))
    end
    (minimum(candidates)...,length(candidates))
end

function scan(failures,out,series)
    failed=Set{Tuple{Int,Int}}()
    for r in readlines(failures)[2:end]
        n,k,mode=split(r,',')[1:3]
        @assert mode=="fixed"
        push!(failed,(parse(Int,n),parse(Int,k)))
    end
    @assert !ispath(out)
    replay(series) do n,k,x,trace
        (n,k) in failed || return
        coarse,h1,b1=profile(x,64)
        fine,h2,b2=profile(x,256)
        @assert 0<fine<=coarse
        Experiment.append_row(out,(;step=n,k,coarse,h1,b1,fine,h2,b2))
        delete!(failed,(n,k))
    end
    @assert isempty(failed)
end

scan(ARGS...)
