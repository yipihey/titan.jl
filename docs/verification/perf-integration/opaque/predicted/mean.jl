# Restore only the exact archived interface mean, including its thin blend.
using Titan
function archived_method(mod,file,name)
    path = joinpath(ENV["QT"],"src",file)
    source = read(path,String)
    i = first(findfirst("@inline function "*name*"(",source))
    j = last(findnext("\nend\n",source,i))
    Base.include_string(mod,source[i:j],path)
end
archived_method(parentmodule(Titan.Residuals.interface_chi),"radiation/MultigroupRad.jl","interface_chi")
if get(ENV,"PAIR","no")=="yes"
    archived_method(Titan.Residuals,"hydro/IRPower.jl","_face_tie")
end
include(get(ENV,"PROBE","frozen")*".jl")
