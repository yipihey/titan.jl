# Cross-check the pressure inversion with the reader shipped in Titan v1.
include("../archive/julia/SCVH.jl")
using Titan.FreeEnergyEOS: u_offset

function check_scvh(dir,input)
    SCVH.DIR[]=dir
    header,records...=readlines(input)
    @assert header=="step,k,model,case,rho,X,T,p,linear,cubic,bias,spread"
    @assert length(records)==910
    worst=0.
    for line in records
        rho,X,T,_,linear=parse.(Float64,split(line,',')[5:9])
        state=SCVH.state(rho,T;X)
        # Check that neither of the two bracketing isotherms in
        # either table is clipped in the archived interpolation.
        for tab in SCVH.tables()
            i=searchsortedfirst(tab.logT,log10(T))
            @assert 1<i<=length(tab.logT)
            for j in (i-1,i)
                @assert first(tab.logP[j])<log10(state.p)<last(tab.logP[j])
            end
        end
        err=abs(log10(state.p)-log10(linear))
        # V1 terminates at a bracket width of 1e-12 dex.
        @assert err<1e-12
        worst=max(err,worst)
    end
    println(length(records)," pressure inversions checked, max log10 P difference = ",worst)
end

# Neville interpolation for an independent check of the tensor cubic.
function interpolate(grid,x,value)
    start=searchsortedfirst(grid,x)-2
    nodes=grid[start:start+3]
    v=[value(i) for i in start:start+3]
    for order in 1:3, i in 1:4-order
        t=(x-nodes[i])/(nodes[i+order]-nodes[i])
        v[i]=v[i]+t*(v[i+1]-v[i])
    end
    first(v)
end

function cubic(tab,T,P,c)
    interpolate(tab.logT,log10(T),j->
        interpolate(tab.logP[j],log10(P),k->tab.cols[j][k,c-1]))
end

function check_energy(file,count)
    header,records...=readlines(file)
    @assert startswith(header,"step,k,rho,X,u,offset,T,p,T_linear,linear,T_cubic,cubic,")
    @assert length(records)==count
    H,He=SCVH.tables()
    worst=0.
    for row in records
        fields=split(row,',')
        rho,X,u,offset,_,_,tl,pl=parse.(Float64,fields[3:10])
        @assert isapprox(offset,u_offset(X);rtol=4eps())
        v1=SCVH.state(rho,tl;X)
        if fields[1]=="235"
            @assert fields[11]==fields[12]==""
            @assert max(abs(log10(v1.p/pl)),abs(log10(v1.u/(u+offset))))<1e-12
            continue
        end
        tc,pc=parse.(Float64,fields[11:12])
        value(tab,c)=10^cubic(tab,tc,pc,c)
        volume=X/value(H,4)+(1-X)/value(He,4)
        energy=X*value(H,6)+(1-X)*value(He,6)
        error=maximum(abs,(log10(v1.p/pl),log10(v1.u/(u+offset)),
                           log10(volume*rho),log10(energy/(u+offset))))
        @assert error<1e-12
        worst=max(worst,error)
    end
    println(length(records)," fixed-energy states checked, max log10 difference for pairs = ",worst)
end

if abspath(PROGRAM_FILE)==(@__FILE__)
    check_scvh(ARGS[1],joinpath(ARGS[2],"cells.csv"))
    check_energy(joinpath(ARGS[2],"energy.csv"),182)
    check_energy(joinpath(ARGS[2],"history.csv"),58)
end
