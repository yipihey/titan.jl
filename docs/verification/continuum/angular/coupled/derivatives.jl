ENV["TITAN_GATES_ONLY"]="probe"
include(joinpath(pwd(),"test","test_production_gates.jl"))
function inspect(label, st,cfg,bc,dt,eqs)
    reference=(1e-2,3e-3,1e-3,3e-4,1e-4,3e-5)
    steps=sort(unique([reference...;10. .^collect(-6.:0.25:-1.)]),rev=true)
    c=_fd5_check(st,cfg,bc,dt,1.;eps_list=steps)
    for e in eqs
        rows=e:c.L.neqn:length(c.Jv)
        ids=[findfirst(==(v),steps) for v in reference]
        err=c.errs[rows,ids]
        orig=vec(minimum(err,dims=2))
        p=vec(minimum(max.(err[:,1:end-1],err[:,2:end]),dims=2))
        @show label e maximum(orig) maximum(p) maximum(c.best[rows]) maximum(c.pair[rows])
        for k in unique([argmax(orig),argmax(p),argmax(c.best[rows]),argmax(c.pair[rows])])
            i=rows[k]
            for j in eachindex(steps)
                println(join((label,e,k,steps[j],c.Jv[i],c.fd[i,j],c.errs[i,j]),","))
            end
        end
        flush(stdout)
    end
end
let (s,c,b)=_state_ionfront(nz=100)
    inspect("ion",s,_with(c;convection=_with(c.convection;enabled=false)),b,1e3,[5])
end
let (s,c,b)=_state_abn02(nz=100,nsteps=2)
    _nkgate("abn",s,c,b,s.dt_next,1.;fixed_dofs=[EqLayout(c).iu])
    inspect("abn",s,c,b,s.dt_next,[9,13])
    inspect("jitter",_jittered(s),c,b,s.dt_next,[9,13])
end
