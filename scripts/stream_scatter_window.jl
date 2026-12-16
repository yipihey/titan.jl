# Continuous, isolated test of scattering convergence before mixed transport.
# Reuse the unmodified streaming guard, H2 checks and adaptive controller.
using SHA
abspath(PROGRAM_FILE)==(@__FILE__) || error("Use a fresh process")
length(ARGS)==8 || error("Expected PASSES TABLES RUN PIN SCHEDULE PARENT LAST NEW_DIR")
const ir_passes=parse(Int,popfirst!(ARGS))
ir_passes>=2 || error("Need at least the original two passes")
const origin_step=200
const origin_sha="a7d65ae7f33e419b4e445df2debd146ef223b6feecdb46a99084322e7d86740b"

# Keep the original driver byte-identical for comparison and restart.
const driver=joinpath(@__DIR__,"cloud_ir_coupled.jl")
src=read(driver,String)
@assert bytes2hex(sha256(src))=="d61fdbbc7f7b7c8731f935ab1b1f9ed2ce937812589f8fc92aada63504cfecde"
body=first(split(src,"if ARGS==[\"--test\"]"))
reader="read_stream(resume,cfg,initial,contract)"
@assert count(reader,body)==1
Base.include_string(Main,replace(body,
    "abspath(PROGRAM_FILE)==(@__FILE__) || error(\"Use a fresh Julia process\")"=>"",
    reader=>"read_trial(resume,cfg,initial,contract)"),driver)

const probe=joinpath(@__DIR__,"stream_scatter_probe.jl")
src=read(probe,String)
@assert bytes2hex(sha256(src))=="a0a568b401abb41849a075a5be4ee1ccc870bce71b2c551f454a658f9d9f9510"
Base.include_string(Main,src[first(findfirst("function transport!(",src)):first(findfirst("function record!(",src))-1],probe)

function read_trial(path,cfg,initial,contract)
    # The only allowed import from the original run is the intact step 200
    # bundle. Every descendant must match this experiment, including passes.
    original=Experiment.digest(joinpath(path,"stream.h5"))==origin_sha
    expected=copy(contract)
    contract["scatter_trial"]=Dict("passes"=>ir_passes,"ancestor"=>origin_sha,
        "driver"=>Experiment.digest(@__FILE__),"probe"=>Experiment.digest(probe))
    state=read_stream(path,cfg,initial,original ? expected : contract)
    (original ? state[1].step==origin_step : state[1].step>origin_step) ||
        error("Unexpected trial parent")
    state
end

use_ray_rows!(ARGS[2])
Base.invokelatest(run_cloud,ARGS[1:4]...,ARGS[7],128,true,parse(Int,ARGS[6]),ARGS[5])
