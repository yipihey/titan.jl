# Conditional two-species reaction increments at archived TR-BDF2 stages.
# Keep the thermal, radiation, transport and ionization histories fixed.
include("graded_increment.jl")
using LinearAlgebra: I

function paired_stage(st,old,cfg,bc,L,h,θ,shells)
    h2 = capture_stage(st,old,cfg,bc,L,h,θ,shells)
    hd = front_stage(st,old,cfg,bc,L,h,θ,shells;species=P.I_HD)
    map(shells,h2,hd) do k,u,v
        u.g==v.g || error("Different stage masses")
        dx = channels(u.a,Float64;with_hd=true)
        raw = [u.chem,v.chem]
        u.eval_mass*dx==raw || error("Different stage rates")
        transport = [u.adv+u.mix,v.adv+v.mix]
        (;u.a,u.g,u.eval_mass,h,θ,raw,transport,x=[u.x,st.x_chem[P.I_HD,k]])
    end
end

function solve_pair(r,history,x0,S,scale)
    p = (history + S(r.h)*r.transport)/r.g
    q = S.(r.x)-p
    y = S.([r.a.h2,r.a.xHD])
    function increment(z)
        0<z[1]<1-r.a.hp-r.a.d_over_h*z[2] && 0<z[2]<1-r.a.xDp ||
            error("Outside chemical simplex")
        a = merge(r.a,(;h2=z[1],xHD=z[2]))
        (S(r.h)*r.eval_mass/r.g)*channels(a,S;with_hd=true)
    end
    # Center differences on the actual chemistry inputs. A change in q
    # has only θ times that effect on the reaction evaluation point.
    limits = [1-r.a.hp-y[1]-r.a.d_over_h*y[2],1-r.a.xDp-y[2]]
    widths = S==Float64 ? scale*cbrt(eps(Float64))*min.(limits,y) : S.(eps.(Float64.(y)))
    D = Matrix{S}(undef,2,2)
    for j in 1:2
        lo,hi = copy(y),copy(y)
        lo[j] -= widths[j]
        hi[j] += widths[j]
        D[:,j] = r.θ*(increment(hi)-increment(lo))/(hi[j]-lo[j])
    end
    A = I-D
    if S==Float64
        q += A \ (r.h/r.g*r.raw-q)
    else
        production(v) = increment(r.θ*(p+v)+(1-r.θ)*x0)
        for _ in 1:4
            q += A \ (production(q)-q)
        end
        all(abs.(production(q)-q) .<= eps(Float64)*abs.(q)) || error("Unresolved joint increment")
    end
    (;x=p+q,q,D)
end

function joint_stages(a,b,m0,x0,bits,scale)
    setprecision(BigFloat,max(bits,128)) do
        S = bits==53 ? Float64 : BigFloat
        start = S.(x0)
        m = m0*start
        f = solve_pair(a,m,start,S,scale)
        mg = a.g*f.x
        l = solve_pair(b,mg+B_BDF*(mg-m),start,S,scale)
        all(isfinite,f.q) && all(isfinite,l.q) || error("Nonfinite source")
        dx = (1+S(B_BDF))*a.g/b.g*f.q+l.q
        result = map(Float64,(;tr_H2=f.q[1],tr_HD=f.q[2],end_H2=l.q[1],end_HD=l.q[2],
             chem_H2=dx[1],chem_HD=dx[2],H2=l.x[1],HD=l.x[2],
             tr_cross=f.D[1,2]*f.D[2,1]/(f.D[1,1]*f.D[2,2]),
             end_cross=l.D[1,2]*l.D[2,1]/(l.D[1,1]*l.D[2,2])))
        (;mid=Float64.(f.x),last=Float64.(l.x),reaction=Float64.(dx),result)
    end
end

joint(a,b,m0,x0,bits,scale) = joint_stages(a,b,m0,x0,bits,scale).result

function replay_pair(lit,root,out,step,bins...)
    function observe(before,stage,st,cfg,bc,L,info,lines,res,ledger)
        n = st.nz==101 ? 1 : st.nz==137 ? 2 : error("Unknown grid")
        old = build_old_stage(before,cfg)
        bdf = combine_bdf2_old(before,stage,cfg;bc,old_n=old)
        tr = paired_stage(stage,old,cfg,bc,L,GAMMA*info.dt_used,0.5,1:n)
        final = paired_stage(st,bdf,cfg,bc,L,C2*info.dt_used,1.,1:n)
        for k in 1:n
            x0 = before.x_chem[[I_H2,P.I_HD],k]
            a,b = tr[k],final[k]
            for (bits,scale) in ((128,1.),(256,1.),(53,1.),(53,0.5))
                result = joint(a,b,old.dm[k],x0,bits,scale)
                Experiment.append_row(joinpath(out,"joint.csv"),
                  (;st.nz,info.step,info.bins,info.bin,k,bits,scale,initial_HD=x0[2],
                    saved_HD=b.x[2],tr_hd_flux=a.transport[2],end_hd_flux=b.transport[2],result...))
            end
        end
    end
    refine_cloud_step(replay_tables(lit,root),root,out,parse(Int,step),parse.(Int,collect(bins));observe)
end

abspath(PROGRAM_FILE)==(@__FILE__) && replay_pair(ARGS...)
