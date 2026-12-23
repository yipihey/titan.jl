# Frozen arithmetic ablations for archived Run 108. Never installed in the solver.
include("graded_pair_replay.jl")

function reverse_inputs(s,species)
    (;d,h,eq,ions,ne) = s
    if species==:H2
        return (;a=h.nH_mol,b=h.nH_mol,x=d.nH2,lnK=eq.lnK_H2,
                factor=h.R_3b_neu,n=d.nH_tot/2)
    end
    # Use the original Run 108 guard. Newer solvers changed it.
    saha = P._scx(-eq.lnK_H,d.nDp,ne)
    limit = 1.0e6*saha+1.0e3*d.nD_tot*h.mol_t_gate
    (;a=h.nH_mol,b=P._smooth_min4(d.nD,limit),x=d.nHD,lnK=ions.lnK_HD,
      factor=h.R_3b_neu,n=d.nD_tot)
end

function factored_K(s,species,par,lnK)
    (;T,eq) = s
    lH = P._lam3(P.M_H,T)
    ratio = P._lam3(2.0*P.M_H,T)/(lH*lH)
    z = P.lnZ_H2(T,zero(T);par)
    shift = eq.dμ[1]-2.0*eq.dμ[2]
    energy = species==:H2 ? P.D0_H2_ERG : P.D0_HD_ERG
    binding = energy/(P.K_BOLTZ*T)
    log(ratio)+2.0*eq.lnZH_id-z+shift-binding == lnK || error("Different equilibrium inputs")
    ratio*exp(2.0*eq.lnZH_id-z+shift-binding)
end

function comparison(s,w,raw,ref,h,species,par)
    f = reverse_inputs(s,species)
    g = reverse_inputs(w,species)
    (;a,b,x,lnK,factor,n) = f
    abs(lnK)<680 && all(y->isnormal64(y),(a,b,x,exp(lnK),x*exp(lnK),a*b)) ||
        error("Expected representable products")
    current = factor*(a*b-P._xexp(lnK,x))
    if species==:H2
        current==s.h.R_H2_3b_neu || error("Different neutral rate")
    end
    # Replace only the neutral three-body channel. Accumulate the comparisons
    # in high precision so the subtraction itself cannot hide small effects.
    baseline = BigFloat(h)*(BigFloat(raw)-ref)
    delta(rate) = BigFloat(h)*(BigFloat(rate)-current)/n
    direct = factor*(a*b-x*exp(lnK))
    split = BigFloat(factor)*(BigFloat(a)*b-BigFloat(x)*exp(BigFloat(lnK)))
    exactK = BigFloat(factor)*(BigFloat(a)*b-BigFloat(x)*exp(g.lnK))
    allwide = g.factor*(g.a*g.b-g.x*exp(g.lnK))
    # A compensated product difference, retaining the rounding of exp(lnK).
    K = exp(lnK)
    function compensated(k)
        z = x*k
        factor*(fma(a,b,-z)-fma(x,k,-z))
    end
    trial = factored_K(s,species,par,lnK)
    values = (;baseline,direct=baseline+delta(direct),comp=baseline+delta(compensated(K)),
              factored=baseline+delta(factor*(a*b-x*trial)),
              factored_comp=baseline+delta(compensated(trial)),
              rounded=baseline+delta(compensated(Float64(exp(g.lnK)))),
              wide=baseline+delta(split),exactK=baseline+delta(exactK),
              other=baseline+BigFloat(h)*(allwide/g.n-BigFloat(current)/n),
              log_error=BigFloat(lnK)-g.lnK,reverse=BigFloat(h)*g.factor*g.x*exp(g.lnK)/g.n)
    map(Float64,values)
end

isnormal64(x) = floatmin(Float64)<=x<=floatmax(Float64)

function probe(saved,k,out)
    (;before,stage,st,cfg,bc,L,old,bdf) = saved
    x0 = before.x_chem[[I_H2,P.I_HD],k]
    a = only(paired_stage(stage,old,cfg,bc,L,GAMMA*st.dt,0.5,k:k))
    b = only(paired_stage(st,bdf,cfg,bc,L,C2*st.dt,1.,k:k))
    sol = joint_stages(a,b,old.dm[k],x0,256,1.)
    for (r,x) in ((a,sol.mid),(b,sol.last))
        θ = r.θ
        defect = rounded_defect(a,b,x0,old.dm[k],sol.mid,x,θ)
        y = Float64.(θ*BigFloat.(x)+(1-θ)*BigFloat.(x0))
        point = merge(r.a,(;h2=y[1],xHD=y[2]))
        s = molecular_state(point,Float64)
        w = molecular_state(point,BigFloat)
        raw = channels(point,Float64;with_hd=true)
        ref = channels(point,BigFloat;with_hd=true)
        for (i,key) in enumerate((:H2,:HD))
            v = comparison(s,w,raw[i],ref[i],r.h,key,point.par)
            target = getproperty(defect,Symbol(:point_,key))
            original = getproperty(defect,Symbol(:binary_,key))
            Experiment.append_row(joinpath(out,"rows.csv"),
                (;st.step,k,theta=θ,species=key,x=x[i],target,original,
                  direct=target-v.direct,factored=target-v.factored))
        end
    end
end

function study(lit,root,dir,out,lo,hi,probes...)
    saved = checked_step(lit,root,dir)
    (;before,stage,st,cfg,bc,L,old,bdf) = saved
    shells = parse(Int,lo):parse(Int,hi)
    1<first(shells)<=last(shells)<st.nz || error("Need interior shells")
    mkdir(out)
    setprecision(BigFloat,256) do
        for k in probes
            probe(saved,parse(Int,k),out)
        end
    end
    for (state,history,h,θ) in ((stage,old,GAMMA*st.dt,0.5),(st,bdf,C2*st.dt,1.))
        samples = paired_stage(state,history,cfg,bc,L,h,θ,shells)
        for (k,r) in zip(shells,samples)
            s = molecular_state(r.a,Float64)
            raw = channels(r.a,Float64;with_hd=true)
            function evaluate(bits)
                setprecision(BigFloat,bits) do
                    w = molecular_state(r.a,BigFloat)
                    ref = channels(r.a,BigFloat;with_hd=true)
                    [comparison(s,w,raw[i],ref[i],h,key,r.a.par) for (i,key) in enumerate((:H2,:HD))]
                end
            end
            low,high = evaluate(128),evaluate(256)
            for (i,species) in enumerate((:H2,:HD))
                all(isfinite,values(high[i])) || error("Nonfinite arithmetic")
                gap = maximum(abs(x-y) for (x,y) in zip(values(high[i]),values(low[i])))
                Experiment.append_row(joinpath(out,"errors.csv"),
                    (;st.step,k,theta=θ,h,species,T=r.a.T,x=r.x[i],
                      eval_x=i==1 ? r.a.h2 : r.a.xHD,gap,high[i]...))
            end
        end
    end
end

abspath(PROGRAM_FILE)==(@__FILE__) && study(ARGS...)
