# Signed powers into the gas for the original Run 108 reconstruction.
function kinetic_power(w,k)
    u = w.uθ
    function excess(j)
        (j==1 || j==length(u)) && return 0.
        donor = w.dmdt[j]>=0 ? j-1 : j
        w.dmdt[j]*(u[donor+1]-u[donor])^2/8
    end
    recon = w.dm_z[k]*(u[k+1]-u[k])*((u[k]+u[k+1])/2-w.u_z[k])
    flux = excess(k)-excess(k+1)
    compression = w.pθ[k]*(w.Aθ[k]*u[k]-w.Aθ[k+1]*u[k+1])
    (;recon,flux,kinetic=recon+flux,compression)
end
