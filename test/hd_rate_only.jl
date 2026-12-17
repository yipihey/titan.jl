# Isolate the HD switch on the solver revision that produced Run 95.
# Only this Julia process sees the change. Use the exact method and
# intersection constant from the committed experiment.
using Titan
using SHA: sha256
import Titan.PrimordialNet as Net

function install_intersection()
    original = "5cca66b4375fc5eb9ce5d0da346754240602c9fc"
    experiment = "6607545c565d626c57a2536a90d3b4e5048c1388"
    root = pkgdir(Titan)
    @assert readchomp(`git -C $root rev-parse HEAD`) == original
    @assert isempty(readchomp(`git -C $root status --porcelain -- src`))
    file = "src/kinetics/PrimordialNet.jl"
    src = read(joinpath(root,file),String)
    @assert bytes2hex(sha256(src))=="8776dc9d64be53eba16cf238ca2cc9ebe794b7d1ea94324a20efc04c135a2f12"
    revised = read(`git -C $root show $(experiment*":"*file)`,String)
    @assert bytes2hex(sha256(revised))=="a7f9d9e052770017aef2b87ee177415efe5935efee48eb1b8ead4cff19d07898"
    function method(text)
        firstline = first(findfirst("@inline function hd_k54(T)",text))
        text[firstline:last(findnext("\nend\n",text,firstline))]
    end
    @assert replace(method(src),"pval(T) <= 2000.0"=>"pval(T) <= HD_K54_JOIN_K")==method(revised)
    constant = only(filter(s->startswith(s,"const HD_K54_JOIN_K = "),split(revised,'\n')))
    Base.include_string(Net,constant*"\n"*method(revised),experiment*":"*file)
end

install_intersection()
include("hd_crossing.jl")
