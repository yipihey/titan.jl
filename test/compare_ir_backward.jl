# Compare the prescribed forward runs with direct ray integration.
using HDF5
include("../scripts/experiment.jl")

function compare_backward(root,file,out)
    ispath(out) && error("Need a fresh CSV")
    reference=[parse.(Float64,split(line,',')) for line in readlines(file)[2:end]]
    length(reference)==100 || error("Need the complete 25-point refinement study")
    cases=(("long","secant",(0,32,64,128)),("moment","moment",(0,32,64,128)),
           ("layer1","layer1",(64,)),("layer2","layer2",(64,128)),("layer4","layer4",(64,)),
           ("layer8","layer8",(64,)),("layer16","layer16",(64,)))
    for (folder,projection,limits) in cases, capacity in limits
        x=h5open(read,joinpath(root,folder,string(capacity),"result.h5"))
        x["capacity"]==capacity || error("Wrong comparison")
        for j in 4:4:length(reference)
            row=reference[j]
            prev=reference[j-1]
            i,k=Int.(row[1:2])
            prev[1:2]==row[1:2] && prev[3]==64 && row[3]==256 || error("Bad quadrature pair")
            relative(a,b)=(a-b)/b
            Experiment.append_row(out,(;projection,capacity,i,k,
                energy=relative(x["energy"][k,i],row[4]),
                pressure=relative(x["pressure"][k,i],row[5]),
                power=relative(x["power_c"][k,i],row[6]),
                dE=relative(prev[4],row[4]),dK=relative(prev[5],row[5]),
                dP=relative(prev[6],row[6])))
        end
    end
end
abspath(PROGRAM_FILE)==(@__FILE__) && compare_backward(ARGS...)
