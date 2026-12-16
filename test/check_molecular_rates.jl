include("compare_molecular_inventory.jl")
include("molecular_fluxes.jl")

function check(path,series)
    @assert !ispath(path) && precision(BigFloat)==256
    replay(series) do n,k,x,trace
        (;T,d,E,b,pt,interval)=x
        r=MI.solve(T,d,E,b,pt;include_D=true,interval)
        a=balances(x,r)
        @assert all(isfinite,values(a))
        Experiment.append_row(path,(;step=n,k,a...))
    end
end

if abspath(PROGRAM_FILE)==(@__FILE__)
    check(ARGS...)
end
