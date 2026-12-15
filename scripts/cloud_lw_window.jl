# Multi-step test of the original LW source with the incoming Newton check.
# A branch may start only from a native reference state. A continuation
# must carry the augmented contract, including this driver's digest.
using SHA
abspath(PROGRAM_FILE)==(@__FILE__) || error("Use a separate process per trajectory")
length(ARGS)==9 || error("Expected TABLES RUN PIN SCHEDULE SERIES OUT FIRST LAST branch|resume|follow")
const window_mode=pop!(ARGS)
window_mode in ("branch","resume","follow") || error("Unexpected checkpoint mode")
const window_last=parse(Int,pop!(ARGS))
const window_first=parse(Int,last(ARGS))
length(readlines(ARGS[4]))<=window_first<=window_last || error("Expected adaptive steps")
push!(ARGS,"original")

# Use the identical, pinned one-step solver and its existing guards.
certificate=joinpath(@__DIR__,"cloud_lw_certificate.jl")
source=read(certificate,String)
@assert bytes2hex(sha256(source))=="01c8655f0370264b47a7ad0648e0e46024fb133aa7e828c5ffc3086700c118e3"
setup=first(split(source,"Base.include_string(Main,String(run_tail),trial)"))
Base.include_string(Main,replace(setup,
    "abspath(PROGRAM_FILE)==(@__FILE__) || error(\"Use an isolated process\")"=>""),certificate)
insert_lw(ARGS[2])

function start_window(path,cfg,initial,contract)
    if window_mode=="follow"
        # The writer publishes the bundle by atomic rename. This timeout
        # only bounds waiting for publication, never the physical advance.
        timedwait(()->isfile(joinpath(path,"sha256")),1800;pollint=2)==:ok ||
            error("No published checkpoint at $path")
    end
    if window_mode=="branch"
        saved=read_stream(path,cfg,initial,contract)
    end
    mark_lw!(contract)
    contract["methods"][basename(@__FILE__)]=Experiment.digest(@__FILE__)
    if window_mode!="branch"
        saved=read_stream(path,cfg,initial,contract)
    end
    saved[1].step==window_first-1 || error("Wrong initial step")
    saved
end

# Replace only the restart hook of the original streaming driver.
@assert Experiment.digest(driver)=="d61fdbbc7f7b7c8731f935ab1b1f9ed2ce937812589f8fc92aada63504cfecde"
original=read(driver,String)
a=first(findfirst("function run_cloud(",original))
method=original[a:last(findnext("\nend\n",original,a))]
@assert count("read_stream(",method)==1
Base.include_string(Main,replace(method,"read_stream("=>"start_window("),driver)
Base.invokelatest(run_cloud,ARGS[1:4]...,folder,128,true,window_last,
                  joinpath(ARGS[5],"checkpoint-$(window_first-1)"))
