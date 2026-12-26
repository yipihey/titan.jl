# Conditional H₂ stage solve. All other stage variables, incident
# radiation, shielding and tracer transport are held at replay values.
include("graded_precision.jl")

function capture_stage(st,old,cfg,bc,L,h,θ,shells)
    empty!(inputs)
    rows = front_stage(st,old,cfg,bc,L,h,θ,shells)
    w = _resid_ws(Float64,st.nz,L.ng,L.ns,st.nnuc)
    map(shells,rows) do k,r
        a = inputs[(w.dθ[k],w.Tθ[k])]
        a.h2==w.xθ[I_H2,k] || error("Wrong stage input")
        nH = a.rho*a.X/P.M_H
        w.dmθ[k]*((2/nH)*channels(a,Float64).net)==r.chem || error("Stage rate mismatch")
        (;r...,a,h,θ,x=st.x_chem[I_H2,k],eval_mass=w.dmθ[k])
    end
end

function advance_fraction(r,history,initial_x)
    # q is the chemical increment in units of the new shell mass.
    # Storage is linear in q. Rebuild the reaction at the stage fraction.
    transport = BigFloat(r.h)*(BigFloat(r.adv)+r.mix)
    predicted = (history+transport)/r.g
    factor = BigFloat(r.h)*r.eval_mass/r.g*2*P.M_H/(BigFloat(r.a.rho)*r.a.X)
    function production(q)
        x = r.θ*(predicted+q)+(1-r.θ)*initial_x
        0<x<1-r.a.hp || error("Nonphysical stage fraction")
        factor*channels(merge(r.a,(;h2=x)),BigFloat).net
    end
    q = BigFloat(r.x)-predicted
    δ = BigFloat(eps(r.a.h2))/r.θ
    derivative = (production(q+δ)-production(q-δ))/(2δ)
    derivative<0 || error("Expected a locally restoring reaction")
    for _ in 1:4
        q += (production(q)-q)/(1-derivative)
    end
    error_q = production(q)-q
    abs(error_q)<=eps(Float64)*abs(q) || error("Unresolved chemical increment")
    x = predicted+q
    (;x,q,error_q,derivative,shift=(x-r.x)/eps(r.x),transport)
end

function conditional(a,b,m0,x0,bits)
    setprecision(BigFloat,bits) do
        mx0 = BigFloat(m0)*x0
        first = advance_fraction(a,mx0,BigFloat(x0))
        mxg = first.x*a.g
        last = advance_fraction(b,mxg+B_BDF*(mxg-mx0),BigFloat(x0))
        chem = ((1+BigFloat(B_BDF))*first.q*a.g+last.q*b.g)/b.g
        flux = ((1+BigFloat(B_BDF))*first.transport+last.transport)/b.g
        gap = last.x-mx0/b.g-flux-chem
        abs(gap)<=eps(Float64)*abs(chem) || error("Unclosed stage budget")
        (;bits,tr_q=Float64(first.q),end_q=Float64(last.q),chem_x=Float64(chem),
          flux_x=Float64(flux),x=Float64(last.x),gap=Float64(gap),
          tr_shift=Float64(first.shift),end_shift=Float64(last.shift),
          tr_slope=Float64(first.derivative),end_slope=Float64(last.derivative),
          tr_error=Float64(first.error_q),end_error=Float64(last.error_q))
    end
end

# One Newton correction to the reaction increment, with transport and
# other species fixed. The residual is in fraction units. Carry the first
# correction into the BDF history before rounding the updated fraction.
function linear_stage(r,history,scale)
    x = r.a.h2
    # A centered derivative balances second-order truncation with
    # roundoff divided by stencil width. Stay inside the H simplex.
    neutral = 1-r.a.hp-x-r.a.d_over_h*r.a.xHD
    δ = scale*cbrt(eps(Float64))*min(x,neutral)
    0<x-δ<x<x+δ<x+neutral || error("Cannot difference inside simplex")
    rate(z) = channels(merge(r.a,(;h2=z)),Float64).net
    df = (rate(x+δ)-rate(x-δ))/((x+δ)-(x-δ))
    slope = r.h*r.θ*(r.eval_mass/r.g)*(2/(r.a.rho*r.a.X/P.M_H))*df
    slope<0 || error("Expected a locally restoring reaction")
    q0 = (muladd(r.g,r.x,-history)-r.h*(r.adv+r.mix))/r.g
    raw = r.h*(r.chem/r.g)
    correction = (raw-q0)/(1-slope)
    (;q=q0+correction,correction,slope,raw)
end

function linear_pair(a,b,m0,x0,scale)
    mx0 = m0*x0
    f = linear_stage(a,mx0,scale)
    mxg = muladd(a.g,f.correction,a.g*a.x)
    l = linear_stage(b,mxg+B_BDF*(mxg-mx0),scale)
    chem = (1+B_BDF)*f.q*(a.g/b.g)+l.q
    (;scale,tr_q=f.q,end_q=l.q,chem_x=chem,tr_slope=f.slope,end_slope=l.slope,
      tr_raw=f.raw,end_raw=l.raw,tr_delta=f.correction,end_delta=l.correction)
end

function replay_increment(lit,root,out,step,bins...)
    function observe(before,stage,st,cfg,bc,L,info,lines,res,ledger)
        n = st.nz==101 ? 1 : st.nz==137 ? 2 : error("Unknown grid")
        old = build_old_stage(before,cfg)
        bdf = combine_bdf2_old(before,stage,cfg;bc,old_n=old)
        tr = capture_stage(stage,old,cfg,bc,L,GAMMA*info.dt_used,0.5,1:n)
        final = capture_stage(st,bdf,cfg,bc,L,C2*info.dt_used,1.,1:n)
        for k in 1:n
            a,b = tr[k],final[k]
            m0,x0 = old.dm[k],before.x_chem[I_H2,k]
            id = (;st.nz,info.step,info.bins,info.bin,k)
            for bits in (128,256)
                result = conditional(a,b,m0,x0,bits)
                Experiment.append_row(joinpath(out,"increments.csv"),
                    (;id...,m0,x0,mg=a.g,m1=b.g,original=b.x,result...))
            end
            for scale in (1.,0.5)
                result = linear_pair(a,b,m0,x0,scale)
                Experiment.append_row(joinpath(out,"linear.csv"),(;id...,result...))
            end
        end
    end
    refine_cloud_step(replay_tables(lit,root),root,out,parse(Int,step),parse.(Int,collect(bins));observe)
end

abspath(PROGRAM_FILE)==(@__FILE__) && replay_increment(ARGS...)
