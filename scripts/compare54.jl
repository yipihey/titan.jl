# Isolate the other branch's heat flux and response kernels without
# loading a second Titan package or evolving a different physics model.
module Comparison54
import Titan: Constants, FermiDirac, FreeEnergyEOS
const COMMIT = "54c5d2dade4db21df02f5634d135235cf67123a9"
for filename in ("LinearResponse.jl","TDC.jl")
    object = COMMIT * ":src/convection/" * filename
    source = read(`git -C $(@__DIR__) show $object`,String)
    Base.include_string(@__MODULE__,source,object)
end
end
