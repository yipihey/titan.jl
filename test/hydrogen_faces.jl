# Endpoint diagnostic only. A TR midpoint has a different evaluation state.
using Titan, HDF5, Printf
using Titan.MeshMotion: vanleer_face
using Titan.Residuals: graded_face, _doh_from_yp_yd

function scan(root,start,stop)
    for step in start:stop
        path=joinpath(root,"ck",@sprintf("ck_%09d.h5",step))
        h5open(path,"r") do f
            @assert read_attribute(f["meta"],"step")==step
            r,u,x,y=map(k->read(f["state/"*k]),("r","u","x_chem","Y_nuc"))
            n=size(x,2)
            rc=0.5.*(r[1:n]+r[2:n+1])
            for j in 2:n
                u[j]==0 && continue
                k=u[j]>0 ? j-1 : j
                function evaluate(face)
                    scalar(s)=face(view(x,s,:),r,rc,u[j],j,n)
                    hp,h2,dp,hd=scalar(1),scalar(2),scalar(5),scalar(6)
                    # The D/H ratio is an abundance per shell. Use the donor
                    # for this check and record the neighbouring difference.
                    ratio(i)=_doh_from_yp_yd(y[1,i],y[2,i])
                    (;hp,h2,dp,hd,H=1-hp-h2-ratio(k)*hd,D=1-dp-hd,ratio=ratio(k),
                     spread=abs(ratio(j)-ratio(j-1)))
                end
                a=evaluate(vanleer_face)
                b=evaluate(graded_face)
                if min(a.H,a.D,b.H,b.D,a.h2,a.hd,b.h2,b.hd)<0
                    println(join((step,j,k,u[j],a.ratio,a.spread,a.H,a.D,a.h2,a.hd,b.H,b.D,b.h2,b.hd),","))
                end
            end
        end
    end
end

println("step,j,k,u,doh,spread,old_H,old_D,old_h2,old_hd,graded_H,graded_D,graded_h2,graded_hd")
for i in 1:3:length(ARGS)
    scan(ARGS[i],parse(Int,ARGS[i+1]),parse(Int,ARGS[i+2]))
end
