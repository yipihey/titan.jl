# Isolate the three failing D1 assertions on the exact production
# fixtures. Standalone process. Only use the test file's fixture builders.
using Titan
withenv("TITAN_GATES_ONLY"=>"fixtures") do
    include(joinpath(pkgdir(Titan),"test","test_production_gates.jl"))
end

function scan(io,label,st,cfg,bc,dt,eqs;centre=false,phase=0.)
    L = EqLayout(cfg)
    n = (st.nz+1)*L.neqn
    old = build_old_stage(st,cfg)
    sc = compute_scales(st,cfg)
    v = [0.7*sin(1.3*i+0.5+phase)+0.3*cos(0.7*i+phase) for i in 1:n]
    centre && (v[L.iu]=0.)
    v ./= norm(v)
    ad = zeros(n)
    jv_ad!(ad,v,st,old,sc,cfg,bc,L,dt,1.)
    all(isfinite,ad) || error("Nonfinite derivative")
    scales = [maximum(abs,view(ad,i:L.neqn:n)) for i in 1:L.neqn]
    p,m,pp,mm = ntuple(_->similar(ad),4)
    for exponent in 1:11, multiplier in (3.,1.)
        h = multiplier*10.0^(-exponent)
        for (r,d) in ((p,h),(m,-h),(pp,2h),(mm,-2h))
            residual!(r,d.*v,st,old,sc,cfg,bc,L,dt,1.)
            all(isfinite,r) || error("Nonfinite FD residual")
        end
        for eq in eqs, k in 1:st.nz+1
            i = (k-1)*L.neqn + eq
            fd3 = (p[i]-m[i])/(2h)
            fd5 = (8*(p[i]-m[i])-(pp[i]-mm[i]))/(12h)
            err(f) = abs(ad[i]-f)/max(abs(ad[i]),abs(f),1e-10*scales[eq],1e-30)
            println(io,join((label,phase,eq,k,h,ad[i],fd3,fd5,err(fd3),err(fd5)),','))
        end
    end
    flush(io)
end

function study(out;isolate=false)
    ispath(out) && error("Need new output")
    open(out,"w") do io
        println(io,"fixture,phase,eq,node,h,ad,fd3,fd5,err3,err5")
        if !isolate
            st,cfg,bc = _state_ionfront(nz=100)
            nc = _with(cfg;convection=_with(cfg.convection;enabled=false))
            for phase in (0.,pi/2)
                scan(io,:ion,st,nc,bc,1e3,[5];phase)
            end
        end
        st,cfg,bc = _state_abn02(nz=100,nsteps=2)
        # Perturb one field at a time using exactly the existing D1
        # jitter fixture. No state is advanced from a perturbed input.
        for name in (isolate ? (:E,:T,:rho) : (:cloud,))
            s = copy(st)
            isolate && copyto!(getproperty(s,name),getproperty(_jittered(st),name))
            for phase in (0.,pi/2)
                scan(io,name,s,cfg,bc,s.dt_next,[6,9,13];centre=true,phase)
            end
        end
    end
end

if abspath(PROGRAM_FILE)==(@__FILE__)
    length(ARGS)==1 || (length(ARGS)==2 && ARGS[2]=="--isolate") || error("Expected NEW_FILE [--isolate]")
    study(ARGS[1];isolate=length(ARGS)==2)
end
