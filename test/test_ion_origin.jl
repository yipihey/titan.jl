# Check individual gain/loss sums in 256-bit arithmetic. The initial H₂
# abundance is prescribed, so only the two fast species must be stationary.
include("ion_origin.jl")

function audit_initial(root,tables,out)
    a=origin_seed(root,tables)
    mkdir(out)
    save_initial(joinpath(out,"initial"),a.base,a.balanced)
    for (k,x) in enumerate(a.base.cells)
        s=a.balanced.gas[k]
        fixed=MI.solve(x.T,x.d,x.E,x.b,x.pt;include_D=true,tol=32eps())
        @assert TR.inventory(merge(x.d,(nH=fixed.h,ne=fixed.e)),fixed.ions)==s.z
        flux=balances(x,merge(fixed,(m=x.d.nH2,)))
        # As in check_molecular_inventory, allow the 64-epsilon inventory
        # budget plus as much for independently reconstructed products.
        @assert max(flux.minus,flux.plus)<=128eps()
        Experiment.append_row(joinpath(out,"balance.csv"),(;k,flux.minus,flux.plus,
            hm=s.z[11],mp=s.z[12],h=s.z[1],e=s.z[2],err=maximum(abs,fixed.defects)))
    end
end

if abspath(PROGRAM_FILE)==(@__FILE__)
    audit_initial(ARGS...)
end
