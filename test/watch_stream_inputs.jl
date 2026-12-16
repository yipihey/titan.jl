# Load with -L before a read-only replay. Two extra leading arguments
# identify the producer PID and its output directory. A mixed checkpoint
# is published by one directory rename, after the step profile has closed.
const watch_pid=parse(Cint,popfirst!(ARGS))
const watch_path=realpath(popfirst!(ARGS))
@assert watch_pid>0 && isdir(watch_path)

function wait_for_publication(path,pid)
    while !isdir(path)
        # Signal zero checks existence without interrupting the solver.
        if ccall(:kill,Cint,(Cint,Cint),pid,0)!=0
            isdir(path) || error("Cannot confirm producer PID $pid and missing $path")
            break
        end
        sleep(1)  # Polling cadence only. No time limit on solver work.
    end
end

function native_trial(dir::String,k::Int,contract::Dict;prefix="checkpoint")
    if realpath(dir)==watch_path
        wait_for_publication(joinpath(dir,"$prefix-$k"),watch_pid)
    end
    # Use the ordinary digest, step, configuration and method checks.
    invoke(native_trial,Tuple{Any,Any,Any},dir,k,contract;prefix)
end
