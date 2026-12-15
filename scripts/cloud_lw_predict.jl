# Isolated coupled comparison with the same incoming check. Seed the
# first restricted solve after each ordinary material solve from the
# unnormalized angular moments. Leave all rechecks unmodified.
using SHA
abspath(PROGRAM_FILE)==(@__FILE__) || error("Use an isolated process")
length(ARGS)==8 || error("Expected TABLES RUN PIN SCHEDULE SERIES OUT FIRST LAST")
const stop_after=parse(Int,pop!(ARGS))
const first_step=parse(Int,last(ARGS))
@assert length(readlines(ARGS[4]))<=first_step<=stop_after
push!(ARGS,"matched")
certificate=joinpath(@__DIR__,"cloud_lw_certificate.jl")
text=read(certificate,String)
@assert bytes2hex(sha256(text))=="01c8655f0370264b47a7ad0648e0e46024fb133aa7e828c5ffc3086700c118e3"
setup=first(split(text,"Base.include_string(Main,String(run_tail),trial)"))
hook="Base.include_string(Main,replace(pre,"
@assert count(hook,setup)==1
Base.include_string(Main,replace(setup,
    "abspath(PROGRAM_FILE)==(@__FILE__) || error(\"Use an isolated process\")"=>"",
    hook=>hook*"\n    \"elapsed=@timed lw_probe(x,\"=>\"elapsed=@timed start_probe(pass,x,\",",
    "for f in (\"cloud_lw_certificate.jl\","=>"for f in (\"cloud_lw_predict.jl\",\"lw_formal_guess.jl\",\"cloud_lw_certificate.jl\","),certificate)
include("lw_formal_guess.jl")

function start_probe(pass,x,cfg,bc,solve,dir,budget,method;mid)
    pass==1 || return lw_probe(x,cfg,bc,solve,dir,budget,method;mid)
    L=Experiment.check_layout(x.st,cfg)
    st=copy(x.st)
    if !isnothing(mid)
        @assert x.theta==1 && mid.r==st.r
        st.E[3,:].=mid.E[3,:]
        st.F[3,:].=mid.F[3,:]
    end
    a=formal_guess(st,x,cfg,bc,L,angular_source)
    for k in 1:st.nz
        Experiment.append_row(joinpath(dir,"guess.csv"),
            (;step=st.step+1,solve,k,x.theta,start=st.E[3,k],
              J_energy=a.E[k],H_flux=a.F[k+1],h=a.h[k+1]))
    end
    st.E[3,:].=a.E
    st.F[3,:].=a.F
    lw_probe(merge(x,(;st)),cfg,bc,solve,dir,budget,method)
end

install_formal_guess()
insert_lw(ARGS[2])
Base.invokelatest(run_cloud,ARGS[1:4]...,folder,128,true,stop_after,
                  joinpath(ARGS[5],"checkpoint-$(first_step-1)"))
