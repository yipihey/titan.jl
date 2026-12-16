# Different numerical route to the same integral. Run the actual
# archived expression at 256 bits and subtract the two integral tails.
include("check_lw_slab.jl")
include("../scripts/lw_shell_mean.jl")
using Test

function check(file)
    head,data...=readlines(file)
    @assert head=="step,k,T,N,dN,end,mid,mean,end_bias,mid_bias" && length(data)==600
    errors=Float64[]
    slopes=Float64[]
    for line in data
        fields=split(line,',')
        T,N,dN,right,mid,avg=parse.(Float64,fields[3:8])
        @assert dN>0 && N>=0 && 10<=T<=1e4
        check(x,y)=@assert isapprox(x,y;rtol=32eps())
        check(right,h2_lw_shield(N+dN,T))
        check(mid,h2_lw_shield(N+dN/2,T))
        t,n,d=BigFloat.((T,N,dN))
        a=mg_fshJ(n,t)[2]
        b=mg_fshJ(n+d,t)[2]
        @assert a>b>0
        exact=Float64((a-b)/d)
        check(avg,exact)
        check(h2_lw_shield(LWShellMean.Column(N,dN),T),exact)
        # The local column is a Newton variable. Compare logarithmic
        # responses against the exact moving endpoints of the integral.
        # Absolute errors here are scaled by the mean, so nearly flat
        # responses are compared in units of the shielding itself.
        meanf(x,y,z)=h2_lw_shield(LWShellMean.Column(x,y),z)
        dn=derivative(u->meanf(N*(1+u),dN,T),0.)/avg
        dd=derivative(u->meanf(N,dN*(1+u),T),0.)/avg
        dt=derivative(u->meanf(N,dN,T*(1+u)),0.)/avg
        rightf=mg_fshJ(n+d,t)[1]
        refn=n*(rightf-mg_fshJ(n,t)[1])/(a-b)
        refd=d*rightf/(a-b)-1
        reft=derivative(u->mg_fshJ(n,t*(1+u))[2]-mg_fshJ(n+d,t*(1+u))[2],zero(t))/(a-b)
        for (actual,ref) in ((dn,refn),(dd,refd),(dt,reft))
            push!(slopes,abs(actual-Float64(ref)))
        end
        push!(errors,abs(avg/exact-1))
    end
    println("Checked ",length(data)," cells at ",precision(BigFloat)," bits")
    println("Largest relative difference in column mean ",maximum(errors))
    println("Largest absolute difference in logarithmic derivatives ",maximum(slopes))
    @test maximum(slopes)<=64eps()
    for (n,d,t) in ((0.,0.,100.),(-1.,1.,100.),(0.,1.,1.),(0.,1.,1.1e4))
        @test_throws DomainError h2_lw_shield(LWShellMean.Column(n,d),t)
    end
end

setprecision(BigFloat,256) do
    check(only(ARGS))
end
