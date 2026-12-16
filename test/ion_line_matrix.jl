include("ion_line_transport.jl")

function comparisons(series,root,tables,out,n,lines)
    for (tag,N,allowance) in (("one",1,0.),("weak",1,1e-6),("two",2,0.),
                              ("half",2,1e-6),("four",4,0.),("quarter",4,1e-6))
        path=joinpath(out,tag*string(n))
        if lines
            line_transport(series,root,tables,path,n,N,allowance)
        else
            transport(series,root,tables,path,n,0.,N;allowance,polish=true)
        end
    end
end
if abspath(PROGRAM_FILE)==(@__FILE__)
    length(ARGS)==6 || error("Expected SERIES BOUNDARY TABLES OUT STEP LINES")
    comparisons(ARGS[1:4]...,parse(Int,ARGS[5]),parse(Bool,ARGS[6]))
end
