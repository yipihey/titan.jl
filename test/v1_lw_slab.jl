# Recover v1's shielding primitive and gas partition without running a star.
# The slab has one incident beam with flat band spectrum and constant T.
using SHA
using Titan.AtomicData: h2_lw_shield
using Titan.Constants: EV_ERG, H_PLANCK, K_BOLTZ, DEFAULT_MG6_EDGES_EV
using Printf
const CNn = (;kB=K_BOLTZ)
const EVERG = EV_ERG
const MGLWDNU = Ref((DEFAULT_MG6_EDGES_EV[3]-DEFAULT_MG6_EDGES_EV[2])*EV_ERG/H_PLANCK)

function load_v1()
    file="6e912d821a57dcdf751f46f9b99cae12d3b5d587:julia/MGOpac.jl"
    text=read(`git show $file`,String)
    @assert bytes2hex(sha256(text))=="6a05f0ae97c9f8700ae4f891e15ebe24ea867de456785e5c02f9bd604951929e"
    first=only(findall("function mg_fshJ(",text)).start
    last=findnext("\nend",text,first).stop
    gas=only(filter(line->startswith(line,"mg_fgas(J0) ="),split(text,'\n')))
    Base.include_string(Main,text[first:last]*"\n"*gas,file)
end

function slab(T,column,n)
    f,J,J0=mg_fshJ(column,T)
    @assert isapprox(f,h2_lw_shield(column,T);rtol=8eps())
    @assert 0<J<=J0
    # Integrate the local attenuation and dissociation independently.
    # Uniform in log(1+N/N0) to resolve the unshielded surface.
    grid=range(0.,log1p(column/5e14);length=n+1)
    tau=events=0.
    for i in 1:n
        left,right=5e14*expm1(grid[i]),5e14*expm1(grid[i+1])
        mid=(left+right)/2
        fm,jm,_=mg_fshJ(mid,T)
        @assert isapprox(fm,h2_lw_shield(mid,T);rtol=8eps())
        dtau=(right-left)*fm/jm
        # Solve the constant-opacity cell exactly. The mean flux is
        # normalized by the flux entering the slab.
        mean=exp(-tau)*(-expm1(-dtau)/dtau)
        events+=1.1e8*mean/MGLWDNU[]*(fm*J0/jm)*(right-left)
        tau+=dtau
    end
    absorbed=-expm1(-tau)
    cost=absorbed/(events*EVERG)
    gas=mg_fgas(J0)
    expected=MGLWDNU[]/(1.1e8*J0*EVERG)
    # Linear accumulation of n cells dominates floating point roundoff.
    @assert isapprox(cost,expected;rtol=8n*eps())
    @assert 0<gas<1 && isapprox(cost*gas,4.88;rtol=8n*eps())
    @assert isapprox(exp(-tau)+absorbed*gas+absorbed*(1-gas),1;rtol=4eps())
    (;exact=J/J0,transmission=exp(-tau),cost,gas,error=abs(exp(-tau)-J/J0))
end

function main()
    @assert DEFAULT_MG6_EDGES_EV[2]==11.2 && DEFAULT_MG6_EDGES_EV[3]==13.58993546844375
    println("T_K,column_cm2,cells,exact,transmission,cost_eV,gas_fraction,error")
    for T in (100.,1000.,8000.), col in (1e14,5e20,1e24)
        previous=Inf
        for n in (32,64,128,256,512)
            r=slab(T,col,n)
            @assert r.error<previous
            previous=r.error
            @printf("%.0f,%.6g,%d,%.12g,%.12g,%.12g,%.12g,%.12g\n",
                    T,col,n,r.exact,r.transmission,r.cost,r.gas,r.error)
        end
    end
end
load_v1()
Base.invokelatest(main)
