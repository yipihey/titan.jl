# Shared setup for read-only stage diagnostics with the pinned streaming driver.
length(ARGS)>=6 || error("Expected TABLES RUN PIN TRACE OUT STEP...")
driver=joinpath(@__DIR__,"cloud_ir_coupled.jl")
src=read(driver,String)
bytes2hex(sha256(src))=="d61fdbbc7f7b7c8731f935ab1b1f9ed2ce937812589f8fc92aada63504cfecde" ||
    error("Review streaming equations")
body=first(split(src,"if ARGS==[\"--test\"]"))
Base.include_string(Main,replace(body,
    "abspath(PROGRAM_FILE)==(@__FILE__) || error(\"Use a fresh Julia process\")"=>""),driver)
include("stream_lw_block.jl")
include("stream_lw_response.jl")
