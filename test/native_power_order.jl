# Isolate the prototype's floating-point evaluation order. Apply only
# to this offline replay. Leave the native energy equation unchanged.
using Titan
using SHA
file = joinpath(dirname(pathof(Titan)),"hydro","IRPower.jl")
text = read(file,String)
bytes2hex(sha256(text)) == "fa890667cbf0a27fbe3dda31521f18ab29eac7f692fe9da42bd59453e3dae1e1" || error("Unexpected power-matching implementation")
begin_at = first(findfirst("function _ir_face_power(",text))
end_at = last(findnext("\nend\n",text,begin_at))
body = text[begin_at:end_at]
product = "w.Aθ[j]*w.ur[j]*Ew"
count(product,body)==1 || error("Unknown advection term")
Base.include_string(Titan.Residuals,replace(body,product=>"w.Aθ[j]*(w.ur[j]*Ew)"),file)
include("native_power_window.jl")
