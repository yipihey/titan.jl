# Linear return to fast-species steady state at fixed H+, H2, D,
# He, gas temperature and radiation. Compare fixed h,e with exact
# hydrogen and charge response. No rates enter the evolution.
include("early_hydrogen_inventory.jl")
include("molecular_fluxes.jl")
using LinearAlgebra, StaticArrays, ForwardDiff
using Titan.Constants: G_NEWTON

function timescales(path,args)
    mkdir(path)
    cols=zeros(3)
    function measure(n,k,x,_)
        (;T,d,E,b,pt,interval)=x
        dt,_,width=interval
        k==100 && fill!(cols,0.)
        h=cols[1]
        cols .+= width .* (d.nH,d.nHe,d.nHep)
        r=HI.solve(x,(h,cols[2],cols[3]))
        a=merge(d,(;nHp=r.p))
        # A from the gross reaction sums, independent of Cramer's rule.
        A=SMatrix{2,2,Float64}(balances(merge(x,(;d=a)),r;loss=true))
        trial=merge(a,(;nH2=r.m))
        function roots(y)
            ions=MI.evaluate(T,trial,E,b,pt,true,y[1],y[2]).ions
            SVector(ions.nHm,ions.nH2p)
        end
        y=SVector(r.h,r.e)
        @assert roots(y)==SVector(r.ions.nHm,r.ions.nH2p)
        # f=A(q)*(ions_eq(q)-ions), q=(h,e), dq/dions=-C.
        # At steady state, the term with the derivative of A vanishes.
        C=@SMatrix [1. 2.; 1. -1.]
        B=A*(I+ForwardDiff.jacobian(roots,y)*C)
        rate(M)=minimum(real,eigvals(Matrix(M)))
        frozen,restoring=rate(A),rate(B)
        @assert frozen>0 && isfinite(frozen) && isfinite(restoring)
        tff=sqrt(3π/(32G_NEWTON*x.rho))
        Experiment.append_row(joinpath(path,"modes.csv"),(;step=n,k,T,x.rho,dt,tff,
            hm=r.ions.nHm,mp=r.ions.nH2p,h=r.h,e=r.e,frozen,restoring,
            b11=B[1,1],b12=B[1,2],b21=B[2,1],b22=B[2,2]))
    end
    early(measure,(args...,path))
    replay(args[3]) do n,k,x,a
        n>235 && measure(n,k,x,a)
    end
end

length(ARGS)==4 || error("Expected ROOT PIN SERIES NEW_DIRECTORY")
timescales(ARGS[4],ARGS[1:3])
