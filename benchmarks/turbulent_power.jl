# julia --project=. -t1 benchmarks/turbulent_power.jl > power.csv
# Local comparison with the unmodified parent module. No timing gate.
using Titan, ForwardDiff

module ReferencePower
import Titan: Config, Constants, FermiDirac
const OBJECT = "2ac3f0ee657227d3ec0dd5ed79012cb0ff04bd5f:src/convection/TDC.jl"
Base.include_string(@__MODULE__,read(`git -C $(@__DIR__) show $OBJECT`,String),OBJECT)
end

const old = ReferencePower.TDC
const cur = Titan.TDC
seed(x,i,::Val{0}) = x
seed(x,i,::Val{N}) where N = ForwardDiff.Dual{:probe}(x,ntuple(j->cos(i+j),Val(N)))

function inputs(t,n,width,theta)
    # A stretched grid with nonuniform mass, both flow directions,
    # nonzero volume work, and the old state held fixed under AD.
    field(f,m=n) = [seed(Float64(f(i)),i,width) for i in 1:m]
    w = field(i->i==1 || i==n+1 ? 0. : abs(cos(i)),n+1)
    wo = [sin(i) for i in 1:n+1]
    s = theta*w+(1-theta)*wo
    r = field(i->(i-1)^2,n+1)
    g = t.TDCGeom(n,r,field(i->i^4),field(i->1+i/3),collect(1.:n),
                  field(sin,n+1),field(cos))
    b = t.TDCBack(w,w,w,w,field(i->1/i),field(i->1+sqrt(i)))
    (;w,wo,s,g,b,p=t.TDCPar(),pt=field(i->1+sin(i)))
end

function detailed(t,x)
    t.tdc_exchange(x.w,x.wo,x.g,x.b,0.25,x.p; Ptc=x.pt,wθ=x.s)
end
function before!(out,x)
    q,_ = detailed(old,x)
    out .= old.tdc_gas_exchange(q)
end
function after!(out,x)
    cur.tdc_gas_exchange!(out,x.w,x.wo,x.g,x.b,0.25,x.p; Ptc=x.pt,wθ=x.s)
end

# Include every bit of the derivatives, including their signs at zero.
function same(a,b)
    @assert reinterpret(UInt64,a) == reinterpret(UInt64,b)
end
function sample(f!,out,x,n)
    start = time_ns()
    for _ in 1:n
        f!(out,x)
    end
    (time_ns()-start)/n
end
function compare(n,width::Val{N},theta) where N
    a,b = inputs(old,n,width,theta),inputs(cur,n,width,theta)
    x,px = detailed(old,a)
    y,py = detailed(cur,b)
    same(x,y)
    for key in keys(px)
        same(px[key],py[key])
    end
    gas = similar(x,n)
    before!(gas,a)
    expected = copy(gas)
    after!(gas,b)
    same(expected,gas)
    prior = @allocated before!(gas,a)
    current = @allocated after!(gas,b)
    # Spend similar memory per batch across derivative widths. Alternate
    # order to avoid always measuring one kernel on the warmest cache.
    count = cld(65536,n*(N+1))
    sample(before!,gas,a,1)
    sample(after!,gas,b,1)
    t0,t1 = Float64[],Float64[]
    for i in 1:9
        isodd(i) && push!(t0,sample(before!,gas,a,count))
        push!(t1,sample(after!,gas,b,count))
        iseven(i) && push!(t0,sample(before!,gas,a,count))
    end
    println(join((n,N,theta,count,prior,current,sort!(t0)[5],sort!(t1)[5]),','))
end
println("zones,partials,theta,batch,old_bytes,new_bytes,old_ns,new_ns")
for n in (12,199,1000), width in (0,1,25,43), theta in (0.5,1.)
    compare(n,Val(width),theta)
end
