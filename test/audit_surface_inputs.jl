# The external 300-zone driver does not save its boundary in the checkpoint.
using Titan, Printf
using Titan.ABN02: load_abn02_csv, GEV_TO_G
using Titan.Constants: PC_CM
using Titan.Gravity: ExternalHalo
using Titan.Residuals: BoundarySpec

checkpoint_path(root,k) = joinpath(root,"ck",@sprintf("ck_%07d.h5",k))

function audit_inputs(root)
    initial,c0 = Titan.load_checkpoint(checkpoint_path(root,0))
    @assert initial.step == 0 && initial.nz == 300
    r,rho = load_abn02_csv()["dm_z19_r"]
    halo = ExternalHalo([10.0^x * PC_CM for x in r],[10.0^x * GEV_TO_G for x in rho])
    bc = BoundarySpec(inner_kind=:wall,outer_kind=:inflow,u_outer=initial.u[end],
        rho_outer=initial.rho[end],T_outer=initial.T[end],rad_inner=:reflect,
        rad_outer=:cmb,T_rad_outer=c0.radiation.t_cmb,ext_halo=halo)
    function snapshot(k)
        s,cfg = Titan.load_checkpoint(checkpoint_path(root,k))
        @assert s.step == k && s.r == initial.r && s.nh2lev == 0
        @assert cfg.mesh.mode == :eulerian && cfg.mesh.geometry == :spherical
        @assert cfg.radiation.t_cmb == c0.radiation.t_cmb
        @assert isempty(cfg.microphysics.h2_tables_sha256) && isempty(cfg.microphysics.cia_tables_sha256)
        s,cfg
    end
    bc,snapshot
end
