# Exercise the corrected kernel on the seven failed archived states.
# Use the original solved flux, inertia and face work. No state update.
include("ion_transport.jl")
using Test

function face(row,prefix)
    getfieldvalue(name)=row[prefix*"_"*name]
    ml,mr,A,v,chi,initial,inertia,left,right,F,Fold,W=
        getfieldvalue.(("ml","mr","area","speed","chi","initial","inertia",
                        "left","right","F","prior","work"))
    drag=(ml+mr)*chi/2
    c=(;left,right,inertia,initial,chi,drag,w=0.)
    l,r=Transport.shell_work(c,ml,mr,A,v,F,Fold,0.,W)
    (;l,r,power=A*F)
end

function check(path)
    header,data=Iterators.peel(readlines(path))
    fields=split(header,',')
    maximum(data) do line
        row=Dict(zip(fields,parse.(Float64,split(line,','))))
        inner=face(row,"inner")
        outer=face(row,"outer")
        dt,V=row["dt"],row["volume"]
        div=(outer.power-inner.power)*(dt/V)+(row["drift"]+dt*(inner.r+outer.l))/V
        @test abs(row["original"]-row["reference"])>row["bound"]
        @test abs(div-row["reference"])<=row["bound"]
        abs(div-row["reference"])/row["bound"]
    end
end

@testset "Replayed outer shell work" begin
    @show check(only(ARGS))
end
