# Build an isolated copy for offline comparisons. The live solver and
# its restart contract always refer to the original two files.
module ShortRays
using SHA
function checked_source(name,digest)
    text=read(joinpath(@__DIR__,name),String)
    bytes2hex(sha256(text))==digest || error("Review the optical-depth expansions in $name")
    text
end
paths=checked_source("ir_characteristics.jl","fa15d39d2b00604bdb6a0f1da3c0c39f4b9c8011a3527e38d44387448a3eceb0")
weights=checked_source("ir_weights.jl","2b953f7be6d18642ff8aeb5476972a40706954b8d45ded540111495ff44649f0")
# All four alternating series have decreasing terms here. The
# largest first omitted coefficient is SECOND[6] = 1/(5! * 8).
# At t = 2^-16 the tails in value and first derivative are bounded
# by t^5/960 and 5t^4/960. Use the original path for nested AD.
const short_method="""
@inline function flight_polynomial(x,c::NTuple{16,Float64})
    if value(x) isa Float64 && -0x1p-16 <= value(x) <= 0
        return evalpoly(x,(c[1],c[2],c[3],c[4],c[5]))
    end
    evalpoly(x,c)
end
"""
source=replace(paths,"include(\"ir_weights.jl\")"=>weights)
@assert count("evalpoly(",source)==4
Base.include_string(@__MODULE__,replace(source,"using ForwardDiff: value"=>
    "using ForwardDiff: value\n"*short_method,"evalpoly("=>"flight_polynomial("),@__FILE__)
end
