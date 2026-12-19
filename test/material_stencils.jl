# Re-evaluate selected stencils with the state and background held fixed.
include("material_faces.jl")

function stencil(lit,manifest,root,step,j)
    pins=Dict(parse(Int,first(split(row,',')))=>last(split(row,',')) for row in readlines(manifest)[2:end])
    cfg=Titan.load_config(joinpath(root,"config.toml"))
    replay_tables(lit,cfg)
    file=joinpath(root,"ck",@sprintf("ck_%09d.h5",step))
    @assert bytes2hex(open(sha256,file))==pins[step]
    st,c=Titan.load_checkpoint(file)
    @assert st.step==step && c==cfg
    n,r,u=st.nz,st.r,st.u[j]
    @assert 3<=j<n && !iszero(u)
    old=build_old_stage(st,cfg)
    rc=(r[1:n]+r[2:n+1])/2
    for (name,q) in (("rho",st.rho),("energy",old.e_int),("Y_he3",view(st.Y_nuc,3,:)),("H2",view(st.x_chem,2,:)))
        a=vanleer_face(q,r,rc,u,j,n)
        b=graded_face(q,r,rc,u,j,n)
        println(join((step,j,name,u,r[j],rc[j-2:j+1]...,q[j-2:j+1]...,a,b),","))
    end
end

println("step,j,field,u,r,c0,c1,c2,c3,q0,q1,q2,q3,original,graded")
for i in 3:3:length(ARGS)
    stencil(ARGS[1],ARGS[2],ARGS[i],parse(Int,ARGS[i+1]),parse(Int,ARGS[i+2]))
end
