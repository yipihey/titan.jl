# Decompose the exact D1 temperature row in the ionization front with
# convection disabled. Retain every group and both probe directions.
# Run from the analysis directory with --project=SOLVER.
withenv("TITAN_GATES_ONLY"=>"probe") do
    include(joinpath(dirname(Base.active_project()),"test","test_production_gates.jl"))
end

const SPACINGS = (1e-2,3e-3,1e-3,3e-4,1e-4,3e-5)

# Use the ideal simplex of the input floats rather than constructing a
# rounded intermediate reservoir. None of the D1 fractions need seeding.
function reference(a,b,d,e)
    weight(t) = 1 + t + (t/(1+t))^2/2
    positive(t) = t>=0 ? weight(t) : inv(weight(-t))
    x,y = BigFloat(a),BigFloat(b)
    z = 1-x-y
    @assert min(x,y,z)>1e-300
    u,v = x*positive(BigFloat(d)),y*positive(BigFloat(e))
    return (u,v) ./ (z+u+v)
end

function check_species(f,st,g)
    L=g.L
    for j in 1:st.nz
        x=st.x_chem[:,j]
        i=(j-1)*L.neqn+L.ix0
        v=g.v[i+1:i+6]
        unpack(d) = unpack_species_softmax(x,d,true)
        function values(d)
            a=unpack(d)
            [a.xHp,a.xH2,a.xHep,a.xHepp,a.xDp,a.xHD]
        end
        base=values(zeros(6))
        jac=ForwardDiff.jacobian(values,zeros(6))
        for k in (1,3,5)
            a,b=BigFloat.(x[k:k+1])
            exact=[a*(1-a) -a*b; -a*b b*(1-b)]
            tangent=maximum(abs.(jac[k:k+1,k:k+1]./exact.-1))
            drift=count(base[k:k+1].!=x[k:k+1])
            errors=Float64[]
            for h in SPACINGS, t in (h,-h,2h,-2h)
                d=t.*v
                ref=reference(x[k],x[k+1],d[k],d[k+1])
                got=values(d)
                for m in (0,1)
                    push!(errors,Float64(abs(got[k+m]-ref[m+1])/eps(Float64(ref[m+1]))))
                end
            end
            println(f,join((j,k,drift,Float64(tangent),length(errors),
                            count(>(0.5),errors),maximum(errors)),','))
        end
    end
end

function sample(st,cfg,bc,old,sc,L,v,h,ad,k)
    D = ForwardDiff.Dual{ForwardDiff.Tag{NewtonKrylov._NKJvTag,Float64},Float64,1}
    x = ad ? [D(h*u,ForwardDiff.Partials((u,))) for u in v] : v.*h
    R = similar(x)
    residual!(R,x,st,old,sc,cfg,bc,L,1.e3,1.;lresp_mode=ad ? 2 : 0)
    w = Titan.Residuals._resid_ws(eltype(x),st.nz,L.ng,L.ns,st.nnuc)
    @assert !sc.rad_therm[k] && L.ng==6
    heat = [-C_LIGHT*w.kap_E[j,k]*w.Eθ[j,k]*w.dmθ[k] for j in 1:L.ng]
    lines = [w.Λ_line[j,k]*w.dVθ[k] for j in 1:L.ng]
    emission = [w.emiss[j,k]*w.dmθ[k] for j in 1:L.ng]
    storage = Titan.Residuals._internal_storage(w.dn[k],w.dVn[k],w.en[k],old.gas[k])/1.e3
    result = [R[L.it:L.neqn:end];storage;heat;lines;emission]
    @assert all(isfinite,result)
    ad ? ForwardDiff.partials.(result,1) : result
end

function scan(out,dir,st,cfg,bc,phase,k)
    old=build_old_stage(st,cfg)
    sc=compute_scales(st,cfg)
    gate=_fd5_check(st,cfg,bc,1e3,1.;phase)
    if iszero(phase)
        open(joinpath(dir,"species.csv"),"w") do file
            println(file,"node,index,drift,tangent_rel,samples,outside_half_ulp,worst_ulp")
            setprecision(BigFloat,256) do
                check_species(file,st,gate)
            end
        end
    end
    L=gate.L
    rows=L.it:L.neqn:length(gate.Jv)
    n=length(rows)
    f(t,ad=false)=sample(st,cfg,bc,old,sc,L,gate.v,t,ad,k)
    ad=f(0.,true)
    @assert ad[1:n]==gate.Jv[rows]
    base=f(0.)
    fd(h)=(8*(f(h)-f(-h))-(f(2h)-f(-2h)))/(12h)
    scale=maximum(abs,ad[1:n])
    for (j,h) in enumerate(SPACINGS)
        raw=fd(h)
        @assert raw[1:n]==gate.fd[rows,j]
        # Bin averages keep the same stencil order. Every member contributes
        # with equal weight, including those with large discrepancies.
        for count in (1,8,32)
            slope=count==1 ? raw : sum(fd(h*(0.5+(q-0.5)/count)) for q in 1:count)/count
            denom=max(abs(ad[k]),abs(slope[k]),1e-10*scale,1e-30)
            gap=(slope-ad)/denom
            err=[abs(ad[i]-slope[i])/max(abs(ad[i]),abs(slope[i]),1e-10*scale,1e-30) for i in 1:n]
            @assert all(isfinite,err)
            count==1 && @assert err==gate.errs[rows,j]
            push!(out,(phase=phase,node=k,h=h,count=count,base=base[k],ad=ad[k],fd=slope[k],
                       signed=gap[k],storage=gap[n+1],absorption=Tuple(gap[n+2:n+7]),
                       emission=sum(gap[n+14:n+19]),lines=sum(gap[n+8:n+13]),
                       remainder=gap[k]-sum(gap[n+1:end]),errors=err))
        end
    end
end

function audit(dir)
    st,c,bc=_state_ionfront(nz=100)
    cfg=_with(c;convection=_with(c.convection;enabled=false))
    mkdir(dir)
    results=NamedTuple[]
    for phase in (0.,π/2)
        scan(results,dir,st,cfg,bc,phase,15)
    end
    open(joinpath(dir,"components.csv"),"w") do f
        println(f,"phase,node,h,count,base,ad,fd,signed,storage,g1,g2,g3,g4,g5,g6,emission,lines,remainder")
        for r in results
            println(f,join((r.phase,r.node,r.h,r.count,r.base,r.ad,r.fd,r.signed,r.storage,
                            r.absorption...,r.emission,r.lines,r.remainder),','))
        end
    end
    open(joinpath(dir,"thermal.csv"),"w") do f
        println(f,"phase,count,node,best,pair")
        for phase in (0.,π/2), count in (1,8,32)
            sample=[r for r in results if r.phase==phase && r.count==count]
            @assert Tuple(r.h for r in sample)==SPACINGS
            for k in 1:st.nz+1
                e=[r.errors[k] for r in sample]
                pair=minimum(max.(e[1:end-1],e[2:end]))
                println(f,join((phase,count,k,minimum(e),pair),','))
            end
        end
    end
end

abspath(PROGRAM_FILE) == (@__FILE__) && audit(only(ARGS))
