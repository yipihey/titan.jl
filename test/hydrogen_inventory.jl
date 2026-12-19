# Count shared hydrogen nuclei independently of clipped species densities.
using HDF5, SHA, Printf

function screen(path,first,last)
    for i in first:last
        file=joinpath(path,"ck",@sprintf("ck_%09d.h5",i))
        sha=bytes2hex(open(sha256,file))
        h5open(file,"r") do f
            @assert read_attribute(f["meta"],"step")==i
            x,y,t,dm=map(name->read(f["state/"*name]),("x_chem","Y_nuc","T","m"))
            @assert size(x)==(6,length(t)) && size(y,2)==length(t)==length(dm)-1
            p,d=y[1,:],y[2,:]
            r=d./sqrt.(p.*p.+1.e-120)
            ratio=r./sqrt.(sqrt.(1 .+(r.*r).^2))
            free=1 .-x[1,:].-x[2,:].-ratio.*x[6,:]
            @assert all(isfinite,free) && all(>(0),p) && all(>=(0),d)
            h,k=findmin(free)
            excess=sum(max(-v,0.)*(dm[j+1]-dm[j])*(p[j]+2d[j]) for (j,v) in pairs(free))
            println(join((i,k,h,t[k],x[1,k],x[2,k],x[5,k],x[6,k],ratio[k],count(<(0),free),
                          count(<(-eps(1.)),free),excess,sha),","))
        end
    end
end
println("step,k,free,T,hp,h2,dp,hd,doh,negative,below_eps,excess_g,sha256")
for i in 1:3:length(ARGS)
    screen(ARGS[i],parse(Int,ARGS[i+1]),parse(Int,ARGS[i+2]))
end
