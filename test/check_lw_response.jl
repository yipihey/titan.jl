# Measure both Jacobians on precisely the same nonlinear iterates.
# The faster matrix is always the one used to compute the next step.
using SHA
if abspath(PROGRAM_FILE)==(@__FILE__)
    length(ARGS)>=6 || error("Expected TABLES RUN PIN TRACE OUT STEP...")
    driver=joinpath(@__DIR__,"..","scripts","cloud_ir_coupled.jl")
    src=read(driver,String)
    bytes2hex(sha256(src))=="d61fdbbc7f7b7c8731f935ab1b1f9ed2ce937812589f8fc92aada63504cfecde" ||
        error("Review streaming equations")
    body=first(split(src,"if ARGS==[\"--test\"]"))
    Base.include_string(Main,replace(body,"include(\""=>"include(\"../scripts/",
        "abspath(PROGRAM_FILE)==(@__FILE__) || error(\"Use a fresh Julia process\")"=>""),driver)
end
if abspath(PROGRAM_FILE)==(@__FILE__)
    include("../scripts/stream_lw_block.jl")
    use_ray_rows!(ARGS[2])
end
include("../scripts/stream_lw_response.jl")

struct LWComparison
    path::String
end
Base.show(io::Base.IO,::LWComparison)=print(io,"false")

function lw_system(st,x,cfg,bc,L,check::LWComparison)
    direct=@timed lw_system(st,x,cfg,bc,L,false)
    fast=@timed lw_system(st,x,cfg,bc,L,Val(:response))
    a,b=direct.value,fast.value
    @assert a.indices==b.indices && a.energy==b.energy && a.face==b.face
    change=abs.(b.J.-a.J)
    rows=sum(abs,a.J;dims=2)
    maximum_error=maximum(change./rows)
    # Test the whole row. A length-N sum over shell derivatives can
    # accumulate N rounding errors. Allow both operation orders.
    row_error=maximum(sum(change;dims=2)./rows)
    @assert row_error<=2size(a.J,2)*eps()
    Experiment.append_row(check.path,
        (;step=st.step+1,theta=x.theta,maximum_error,row_error,
          direct_s=direct.time,split_s=fast.time,direct_bytes=direct.bytes,split_bytes=fast.bytes,
          direct_compile=direct.compile_time,split_compile=fast.compile_time))
    b
end

function compare_lw(lit,root,pin,trace,out,steps)
    block_audit(lit,root,pin,trace,out,steps;lagged=LWComparison(joinpath(out,"comparison.csv")))
end

if abspath(PROGRAM_FILE)==(@__FILE__)
    compare_lw(ARGS[1:5]...,parse.(Int,ARGS[6:end]))
end
