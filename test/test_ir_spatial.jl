using Test
include("../scripts/ir_spatial.jl")
using .SpatialIR: fit,raw,feasible

# Independent integral of dI/du=Q-xI, I(0)=P. At x=1e-14 the expression
# for the slope loses up to 42 decimal digits. Use 256-bit arithmetic.
function stationary(P,Q,x)
    x==0 && return (P+Q,P+Q/2,Q/2)
    t=BigFloat(x)
    e=exp(-t)
    w=(1-e)/t
    a=3*(2*(w-e)/t-w)*(P-Q/t)
    Float64.((P*e+Q*w,P*w+Q*(1-w)/t,a))
end

function controls()
    @testset "Exact stationary attenuation and uniform emission" begin
        for x in (0.,1e-14,1e-6,.125,.99,1.,1.01,3.,30.,1e4,1e18)
            @test 1/3<=fit(x)<=1
            for (p,q) in ((1.,0.),(0.,1.),(.5,.5x),(-.25,x))
                ref=stationary(p,q,x)
                for y in (0.,1e-8,.5,10.,1e12)
                    v=raw(p,q,ref[2],ref[3],x,y)
                    @test maximum(abs,v.-ref)<=32eps(1.)*max(1.,maximum(abs,ref))
                end
            end
        end
    end
    @testset "Dark start and infeasible history" begin
        @test raw(1.,0.,0.,0.,0.,8.)[1] ≈ -10/102
        @test feasible(1.,0.,0.,0.,0.,8.,0.,-10/102)==(0.,1/8,-9/32)
        @test isnothing(feasible(0.,0.,-1.,0.,0.,8.,0.,0.))
        @test raw(0.,0.,0.,0.,.5,5.)==(0.,0.,0.)
    end
    @testset "Moment inequalities and two balances on physical input" begin
        for x in (0.,.125,1.,10.,1e5), y in (.125,1.,8.,1e4),
            P in (0.,1.), Q in (0.,1.), old in (0.,1.), slope in (-3.,-1.,0.,1.,3.)
            a0=old*slope
            O,m,a=raw(P,Q,old,a0,x,y)
            if min(O,m-abs(a)/3)<0
                O,m,a=feasible(P,Q,old,a0,x,y,0.,O)
            end
            scale=abs(P)+abs(O)+abs(Q)+2abs(m)+(x+y)*(abs(m)+abs(a)/3)+y*(old+abs(a0)/3)
            @test min(O,m-abs(a)/3)>=-32eps(1.)*max(1.,abs(m))
            @test abs(O-P-Q+x*m+y*(m-old))<=32eps(1.)*scale
            @test abs(O+P-2m+(x*a+y*(a-a0))/3)<=32eps(1.)*scale
        end
    end
end

function pulse(out)
    @assert !ispath(out)
    open(out,"w") do io
        println(io,"steps,project,early,peak_negative,peak_excess,stored,escaped,defect")
        for n in (8,32,128,512), project in (false,true)
            m=a=early=escaped=defect=excess=negative=0.
            for i in 1:8n
                P=Float64(i<=n÷4)
                O,v,b=raw(P,0.,m,a,0.,Float64(n))
                if project && min(O,v-abs(b)/3)<0
                    O,v,b=feasible(P,0.,m,a,0.,Float64(n),0.,O)
                end
                negative=min(negative,O,v-abs(b)/3)
                excess=max(excess,O-1.)
                m,a=v,b
                escaped+=O/n
                i<=n && (early+=O/n)
                defect=max(defect,abs(min(i/n,.25)-m-escaped))
            end
            @test defect<=8n*eps(1.)
            project && @test negative>=-32eps(1.)
            println(io,join((n,Int(project),4early,negative,excess,4m,4escaped,4defect),','))
        end
    end
end

controls()
pulse(only(ARGS))
