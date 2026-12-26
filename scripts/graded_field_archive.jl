# Save the actual material fields used in both accepted Newton solves.
# The final refreshed line transfer may differ from these held coefficients.
include("graded_increment.jl")
include("graded_held.jl")
using HDF5: h5open
using Titan.H2Lines: H2MaterialField

function archive(lit,root,out,step)
    tables = replay_tables(lit,root)
    function observe(before,stage,st,cfg,bc,L,info,lines,res,ledger)
        file = joinpath(out,"stage.h5")
        save_checkpoint(file,stage,cfg)
        copy_stage,c = load_checkpoint(file)
        c==cfg && isequal(stage,copy_stage) || error("Lossy internal stage")
        h5open(joinpath(out,"held.h5"),"w") do io
            for (label,θ,expected) in (("mid",0.5,lines.midpoint_rows),("end",1.,lines.endpoint_rows))
                rows,field = held[θ]
                rows==expected && field.tables===tables || error("Different held solution")
                io[label*"_rows"] = rows
                for key in (:β,:J,:ortho,:ρ,:absorbed)
                    io[label*"_"*string(key)] = getproperty(field,key)
                end
            end
        end
    end
    refine_cloud_step(tables,root,out,step,[1];observe)
    files = [joinpath(root,"ck",@sprintf("ck_%09d.h5",i)) for i in step-1:step]
    Experiment.toml(joinpath(out,"archive.toml"),Dict("step"=>step,
        "initial"=>Experiment.digest(files[1]),"endpoint"=>Experiment.digest(files[2]),
        "stage"=>Experiment.digest(joinpath(out,"stage.h5")),
        "held"=>Experiment.digest(joinpath(out,"held.h5"))))
end

if abspath(PROGRAM_FILE)==(@__FILE__)
    archive(ARGS[1:3]...,parse(Int,ARGS[4]))
end
