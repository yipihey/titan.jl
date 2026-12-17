# Reproduce the stellar benchmark failures or restore only the historical
# angular pressure quadrature in this process. Never write simulation data.
using Titan
using SHA: sha256
using LinearAlgebra: BLAS
include(joinpath(pkgdir(Titan),"scripts","angular_limits.jl"))

function checked_source(path,sha)
    body=read(path,String)
    @assert bytes2hex(sha256(body))==sha
    body
end

function trapezoid_pressure()
    path=joinpath(pkgdir(Titan),"src","radiation","BezierVEF.jl")
    src=checked_source(path,"43d9edc96a1b054166053dc547044707a21056764af0443f907429abd434fd0c")
    code=src[first(findfirst("function bezier_eddfac!",src)):last(findlast("\nend\n",src))]
    # The final module terminator may be a commented end. Restrict
    # replacement to this one function and its locally defined moments.
    code=first(split(code,"\nend\n"))*"\nend\n"
    a=first(findfirst("                K_acc += dm/12",code))
    b=first(findnext("            else",code,a))
    legacy="                K_acc += 0.5 * (m1 * m1 * s1 + m2 * m2 * s2) * dm\n"
    # Both tests have open radiation boundaries. Leave mirror walls alone.
    update="                if outer_reflect\n"*code[a:b-1]*"                else\n"*legacy*"                end\n"
    Base.include_string(Titan.BezierVEF,code[1:a-1]*update*code[b:end],path)
end

function check(mode)
    @assert BLAS.get_num_threads()==Threads.nthreads()==1
    for n in (100,200,400)
        println(mode," ",angular_limits(collect(0:n)./n))
    end
    flush(stdout)
    path=joinpath(pkgdir(Titan),"test","test_benchmarks_100z.jl")
    source=checked_source(path,"ebe3dd9819a5ce9e416d5f5caa6bd9448b7e0f147183a7bb11f7e8a5ad0f962d")
    lines=split(source,'\n')
    # Keep the actual benchmark definitions and all assertions. Blank
    # unrelated tests to retain original file and line numbers.
    lines[61:361].=""
    Base.include_string(Main,join(lines[1:456],"\n")*"\nend\n",path)
end

mode=only(ARGS)
@assert mode in ("native","trapezoid")
mode=="trapezoid" && trapezoid_pressure()
Base.invokelatest(check,mode)
