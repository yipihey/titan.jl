# Offline test of flexible right preconditioning. A GMRES direction
# stores its own preconditioned vector in Z. We can therefore try the
# inexpensive band on vector 1 and build the angular factor only if a
# second vector is requested. Never overwrite Z[:,1] during assembly.
using SHA
include("angle_cloud_step.jl")

const delay_setup = Ref(false)
const setups = Ref(0)
const attempts = Ref(0)
const missed = Ref(0)
const first_only = Ref(0)

function edited_source(filename,digest)
    path=joinpath(pkgdir(Titan),"src","solver",filename)
    bytes=read(path)
    @assert bytes2hex(sha256(bytes))==digest
    String(bytes)
end

function install_probe()
    nk=Titan.NewtonKrylov
    a=edited_source("AngularPreconditioner.jl","4dd7390d6f389382eafa1659ebef89bba878f1a6855ccd4f477bbad0a11a1f5c")
    a=a[first(findfirst("function _angular_factor",a)):end]
    a=first(split(a,"# Starting with z"))
    a=replace(a,"function _angular_factor("=>"function _late_factor(",
                "view(nk.Z, :, 1)"=>"view(nk.Z, :, 2)")
    Base.include_string(nk,a)
    g=edited_source("GMRES.jl","e331490899eeee2c8832d0b5d9a9e50e910c46ca5f3795a5c8b00b31cf2b7995")
    # An unsuccessful delayed direction gets the complete native solve.
    # The fallback is included in every work measurement.
    g=replace(g,"    extra = 0"=>"""
        extra = 0
        if Main.delay_setup[]
            @assert cfg.solver.precond_lw && angular_response === nothing
            fresh_band = precond_scale === nothing && row_precond_scale === nothing
            fresh_band && (nk.lw_factor = nothing)
            Main.attempts[] += 1
            trial = _gmres_solve!(δ,nk,st,old,sc,cfg,bc,L,dt,θ,ω;
                        angular=nk.lw_factor,precond_scale,row_precond_scale,
                        delayed=true,may_build=fresh_band,kwargs...)
            if trial.ok
                fresh_band && trial.iters==1 && (Main.first_only[] += 1)
                return trial
            end
            Main.missed[] += 1
            extra += trial.iters
        end
    """,
    "            nk.lw_factor = _angular_factor"=>"            Main.setups[] += 1\n            nk.lw_factor = _angular_factor",
    "result.ok && return result"=>"result.ok && return (;result...,iters=result.iters+extra)",
    "extra = result.iters"=>"extra += result.iters",
    "                      angular = nothing,"=>"                      angular = nothing, delayed=false, may_build=false,",
    "        k_used = k"=>"""
            k_used = k
            if k==2 && may_build
                Main.setups[] += 1
                response = _lw_response(nk,st,old,sc,cfg,bc,L,dt,θ,u_grid_prescribed)
                angular = nk.lw_factor = _late_factor(nk,L,response)
            end
    """,
    "if angular !== nothing && all(isfinite, δ)"=>"if (delayed || angular !== nothing) && all(isfinite, δ)")
    @assert contains(g,"may_build=false") && contains(g,"_late_factor(nk,L,response)")
    Base.include_string(nk,g)
end

function probe(root,lit,out,label,delayed)
    delay_setup[]=delayed
    for counter in (setups,attempts,missed,first_only)
        counter[]=0
    end
    compare_cloud(root,lit,out,label)
    stats=(;label,delayed,assemblies=setups[],attempts=attempts[],missed=missed[],first_only=first_only[])
    Experiment.append_row(joinpath(out,"setup.csv"),stats)
    println(stats)
    flush(stdout)
end

function suite(lit,out,inputs...)
    @assert iseven(length(inputs)) && !isempty(inputs)
    mkdir(out)
    for (k,(root,label)) in enumerate(Iterators.partition(inputs,2))
        sample=mkdir(joinpath(out,string(k,"-",label)))
        if k==1
            probe(root,lit,joinpath(sample,"warm"),label,false)
            probe(root,lit,joinpath(sample,"warm-delay"),label,true)
        end
        for delayed in (false,true)
            probe(root,lit,joinpath(sample,delayed ? "delay" : "control"),label,delayed)
        end
    end
end

install_probe()
suite(ARGS...)
