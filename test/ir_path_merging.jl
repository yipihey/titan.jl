# Compare an error-based merge with a fixed number of stored intervals.
# Applies only to the prescribed experiment after a successful sweep.
include("ir_path_characteristics.jl")

# Integral of absolute excess intensity. For a sign change, sum the two
# triangular areas. The isotropic bath never supplies a tolerance floor.
function magnitude(width,p)
    a,b=abs(p.mean),abs(p.half)
    width*(a>=b ? a : (b+(a/b)*a)/2)
end

struct MergeBudget{T}
    relative::Float64
    medium::T
end

# With unchanged material, the signal projected onto the downstream
# face is q/chi + (I(x)-q/chi)*exp(-chi*x). Bound the departure from
# its endpoint chord by width^2 max|F''|/8, without dividing by chi.
function curvature(start,p,chi,q)
    width=CT.span(p.stop,start)
    depth=chi*width
    amplitude=width*abs(chi*p.mean-q)+depth*abs(p.half)
    exp(-chi*start[1])*depth*(amplitude+4abs(p.half))/8
end

# One pass over ordered strips. Charge each accepted union the sum of
# its new error bound and all earlier bounds in the growing interval.
# By the triangle inequality the bound for the whole direction is at
# most relative times the initial L1 norm, up to arithmetic roundoff.
function reduce_profile!(f,budget::MergeBudget)
    tol=budget.relative
    @assert 0<=tol<1
    input=output=0
    pieces=f.pieces
    for id in eachindex(f.ends)
        start=CT.origin
        input+=1
        a=pieces[input]
        norm=magnitude(CT.span(a.stop,start),a)
        charged=0.
        while input<f.ends[id]
            input+=1
            b=pieces[input]
            extra=magnitude(CT.span(b.stop,a.stop),b)
            bound,joined=CT.pair(start,a,b)
            accept=charged+bound<=tol*(norm+extra)
            if accept && budget.medium!==nothing
                chi,q=budget.medium[id]
                accept=CT.span(b.stop,start)*curvature(start,joined,chi,q)<=tol*(norm+extra)
            end
            if accept
                a=joined
                norm+=extra
                charged+=bound
            else
                output+=1
                pieces[output]=a
                start=a.stop
                a=b
                norm=extra
                charged=0.
            end
        end
        output+=1
        pieces[output]=a
        f.ends[id]=output
    end
    resize!(pieces,output)
    f
end

function merging(lit,root,out)
    (;s,cfg,geo,χ,q,bath,control,paired)=schedule_inputs(lit,root)
    initial=load_history(geo.disk,s.ir_history)
    n=length(χ)
    medium=[(χ[k],q[k]) for j in 1:n for order in (n:-1:j,j:n) for k in order]
    mkdir(out)
    for protect in (false,true), tol in (cfg.solver.dterr_rtol,cfg.solver.newton_tol,sqrt(eps(Float64)),0.),
        (schedule,times) in ((:direct,control),(:matched,paired)), bins in (1,8,32,64)
        budget=MergeBudget(tol,protect ? medium : nothing)
        t=@timed transport(initial,χ,q,bath,times,bins,Val(:moment),budget)
        (;mean,peak,minimum_I,pieces,before,gap)=t.value
        for k in 1:s.nz
            mean_flux=C_LIGHT*mean[k+1]/face_area(s.r[k+1],true)
            Experiment.append_row(joinpath(out,"merging.csv"),(;schedule,bins,k,mean_flux,peak,minimum_I,
                                  pieces,relative=tol,before,gap,piece_bytes=sizeof(CT.Piece{Float64})*pieces,protect))
        end
        println((;protect,tol,schedule,bins,peak,gap,pieces,t.time,t.bytes))
        flush(stdout)
    end
end

abspath(PROGRAM_FILE)==(@__FILE__) && merging(ARGS...)
