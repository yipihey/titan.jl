# Run-level audit of the upper endpoint in PrimordialNet.k_h2p_radassoc.
# Read only the fields needed, without interpreting a legacy checkpoint
# through a newer SimState constructor.
using HDF5, Printf, SHA
using LinearAlgebra: BLAS

function scan(root,first,last)
    @assert Threads.nthreads()==BLAS.get_num_threads()==1 && 0<=first<=last
    println("step,time_s,time_lo_s,central_K,peak_K,peak_shell,hot_shells,hot_g,sha256")
    for step in first:last
        file=joinpath(root,@sprintf("ck/ck_%09d.h5",step))
        h5open(file,"r") do f
            s=f["state"]
            meta=f["meta"]
            @assert read_attribute(meta,"step")==step
            time=read_attribute(meta,"time")
            lo=read_attribute(meta,"time_lo")
            T=read(s,"T")
            m=read(s,"m")
            @assert all(t->0<t<Inf,T) && length(T)+1==length(m) && iszero(m[1]) && all(>(0),diff(m))
            peak,k=findmax(T)
            hot=findall(>(32000.),T)
            mass=sum(j->m[j+1]-m[j],hot;init=0.)
            println(join((step,time,lo,T[1],peak,k,length(hot),mass,bytes2hex(open(sha256,file))),','))
        end
    end
end

scan(ARGS[1],parse(Int,ARGS[2]),parse(Int,ARGS[3]))
