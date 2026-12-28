# Isolate the pre-705c47f3 interface rule in a separate process.
using Titan
@eval Titan.Residuals begin
    @inline function _absorbing_front_chi(chi_m,chi_p,sig_m,sig_p,dm_m,dm_p,A_j,h,slab_flux::Bool,
                                          E_m,E_p,emiss_m,emiss_p,kap_E_m,kap_E_p)
        interface_chi(chi_m,chi_p,dm_m,dm_p,A_j,slab_flux)
    end
end
include("retries.jl")
