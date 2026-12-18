# Radiation-only diagnostic. The archive stores no gas state. Check
# reconstruction in a fresh process with no path to the original run.
using HDF5, Test
include("ir_causal_window.jl")

const SCHEMA="titan-prescribed-ir-window-v1"
digest(path)=open(io->bytes2hex(sha256(io)),path)
tag(n,cut,k)="$n-$(Int(cut))-$k"

function archive(path,folder)
    data,r,bath=escape_inputs(path)
    mkdir(folder)
    for (n,cut,k,last) in cases
        input=inputs(data,n,cut)
        root=joinpath(folder,tag(n,cut,k))
        mkdir(root)
        for (name,list) in (("past",filter(u->u.step<k,input)),
                            ("future",filter(u->k<=u.step<last,input)))
            file=joinpath(root,name*".h5")
            slabs=[LightSlab(u.h,u.medium...) for u in list]
            h5open(file,"w") do f
                attrs(f)["format_version"]=SCHEMA
                f["source"]=digest(path)
                f["role"]=name
                f["case"]=tag(n,cut,k)
                f["last"]=last
                f["count"]=length(slabs)
                f["r"]=r
                f["bath"]=bath
                write_light_slabs(f,slabs)
            end
            write(file*".sha256",digest(file)*"\n")
        end
    end
end

function unpack(file,name,key,last;sha=chomp(read(file*".sha256",String)))
    digest(file)==sha || error("IR record checksum")
    d=h5open(file,"r") do f
        read_attribute(f,"format_version")==SCHEMA || error("Unknown IR record")
        read(f)
    end
    d["role"]==name && d["case"]==key && d["last"]==last || error("Different replay")
    r,bath=d["r"],d["bath"]
    length(r)==102 && iszero(first(r)) && all(>(0),diff(r)) && 0<bath<Inf ||
        error("Invalid initial state")
    h,chi,q=d["h"],d["χ"],d["q"]
    length(h)==d["count"]>0 && size(chi)==size(q)==(length(r)-1,length(h)) ||
        error("Invalid interval list")
    slabs=[LightSlab(h[i],chi[:,i],q[:,i]) for i in eachindex(h)]
    foreach(s->RW.validate(s,length(r)-1),slabs)
    (;slabs,r,bath,source=d["source"])
end

function resume(folder,out)
    mkdir(out)
    for (n,cut,k,last) in cases
        key=tag(n,cut,k)
        root=joinpath(folder,key)
        file=joinpath(root,"past.h5")
        a=unpack(file,"past",key,last)
        b=unpack(joinpath(root,"future.h5"),"future",key,last)
        a.source==b.source && a.r==b.r && a.bath==b.bath || error("Incompatible future")
        @test_throws ErrorException unpack(file,"future",key,last)
        @test_throws ErrorException unpack(file,"past",key,last;sha=repeat("0",64))
        @test_throws ErrorException unpack(file,"past",tag(n,!cut,k),last)
        replay(Rays.geometry(a.r),a.bath,out,n,cut,k,last,a.slabs,b.slabs)
    end
end

if abspath(PROGRAM_FILE)==(@__FILE__)
    command,path,out=ARGS
    if command=="archive"
        archive(path,out)
    elseif command=="resume"
        @testset "Independent angular restart" resume(path,out)
    else
        error("Use archive HISTORY OUT or resume ARCHIVE OUT")
    end
end
