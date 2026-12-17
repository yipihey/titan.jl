# Re-evaluate the earlier GVAR port on the original mass and velocity
# arrays. Load only its spatial operator. No integrator overrides.
using Titan
using LinearAlgebra: BLAS
include("../scripts/cloud_jump.jl")

module Shell
import Titan: Constants, MeshMotion
const revision="943bec28931be9098dab2535eac6293c05e18fdb"
include_string(@__MODULE__,read(`git show $revision:src/hydro/Gravity.jl`,String),"Gravity.jl")
end

function central_shell(root,out,last)
    cfg=Titan.load_config(joinpath(root,"config.toml"))
    bc=Experiment.read_boundary(joinpath(root,"boundary.toml"))
    @assert cfg.mesh.mode===:eulerian && cfg.hydro.compatible_gravity_work
    h=bc.ext_halo
    halo=Shell.Gravity.ExternalHalo(h.r_tab,h.rho_tab)
    for step in 155:last
        st=archived_cloud_state(root,cfg,step)
        (;r,m,u,n,dm,flux)=face_inputs(st,cfg,h)
        L=Experiment.check_layout(st,cfg)
        R=zeros((n+1)*L.neqn)
        Shell.Gravity.add_gravity_work!(R,L,r,m,u,dm,flux,halo,:shell)
        g,jump=Shell.Gravity.shell_face(r,m,dm,2,halo)
        dual=(dm[1]+dm[2])/2
        @assert flux[2]<0 && u[2]<0 && flux[1]==0
        transfer=-flux[2]*jump
        kinetic=-dual*u[2]*g
        heat=-R[L.it]/dm[1]
        @assert isapprox(2dual*heat,transfer-kinetic;rtol=8eps())
        Experiment.append_row(out,(;nz=n,step,g,jump,rate=flux[2],transfer,kinetic,heat))
    end
end

@assert BLAS.get_num_threads()==Threads.nthreads()==1
root,out=ARGS
ispath(out) && error("Output exists")
central_shell(joinpath(root,"matched/z71-collapse"),out,190)
central_shell(joinpath(root,"density/z86-collapse"),out,234)
