# Test a restricted LW starting estimate before each BDF material solve.
# This is an isolated, single-proposal experiment. TR is the unchanged
# incoming-check trial. Neither stage can publish a partial solution.
using SHA
abspath(PROGRAM_FILE)==(@__FILE__) || error("Use an isolated process")
length(ARGS)==7 || error("Expected TABLES RUN PIN SCHEDULE SERIES OUT STEP")
push!(ARGS,"original")
certificate=joinpath(@__DIR__,"cloud_lw_certificate.jl")
text=read(certificate,String)
@assert bytes2hex(sha256(text))=="01c8655f0370264b47a7ad0648e0e46024fb133aa7e828c5ffc3086700c118e3"

function endpoint_setup(pre)
    start="before=newton(st,"
    finish="before.converged ||"
    @assert count(start,pre)==count(finish,pre)==1
    replace(pre,start=>"""
        if theta==1
            # Preserve the previous midpoint seed for the post-Newton
            # comparison. Change only the starting point handed to Newton.
            x=(;st,old,dt,theta,grid=u_grid_prescribed)
            dir=mkdir(joinpath(folder,"initial-\$solve"))
            initial=lw_probe(x,cfg,bc,solve,dir,8,Val(:response))
            initial.entry.status==:resolved || error("Unresolved endpoint predictor at solve \$solve")
            copyto!(st,initial.st)
        end
        gm=nk.gmres_total
        before=newton(st,""",
        finish=>"""
        Experiment.append_row(joinpath(folder,"material.csv"),
            (;step=st.step+1,solve,theta,dt,before.converged,before.niters,
              before.ncauchy,before.dmax,before.trueres,gmres=nk.gmres_total-gm))
        before.converged ||""")
end

# Use the pinned incoming check and all its original post-solve gates.
hook="Base.include_string(Main,replace(pre,"
methods="for f in (\"cloud_lw_certificate.jl\","
@assert count(hook,text)==count(methods,text)==1
Base.include_string(Main,replace(text,
    "abspath(PROGRAM_FILE)==(@__FILE__) || error(\"Use an isolated process\")"=>"",
    hook=>"pre=endpoint_setup(pre)\n"*hook,
    methods=>"for f in (\"cloud_lw_endpoint.jl\",\"cloud_lw_certificate.jl\","),certificate)
