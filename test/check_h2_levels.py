"""H2 thermal benchmark and density dependence of the Run 96 molecular fraction."""
import math
from pathlib import Path
import sys

from check_continuous_hd import SOLVERS, audit
from check_hd_response import measure_trials
from check_hd_thermal import R
from cloud_dissociation import (D0, H_LEVELS, KB, dissociation_constant, neutral_mode,
                                partition, read_eos, read_states)
from cloud_prefix import file_digest
from compare_projection_window import records, save


def standard(row):
    """Convert H formation data for 1/2 H2 -> H to H2 -> 2H, in cm^-3."""
    t = float(row["T"])
    logp = -2000*float(row["G_kJ_mol"])/(R*t)
    # Both tabulated columns are rounded to the last of three decimals.
    if not abs(logp/math.log(10)-2*float(row["log10Kf"])) <= 0.001 + 1/(R*t*math.log(10)):
        raise ValueError("Inconsistent Gibbs and log K columns")
    return (1e6/(KB*t))*math.exp(logp)  # 0.1 MPa = 10^6 dyn/cm^2


def moments(t,levels):
    """Partition sum, mean excitation in erg and heat capacity in units of k_B."""
    z = partition(t,levels)
    probabilities = [(e,g*math.exp(-e/(KB*t))/z) for e,g in levels]
    mean = math.fsum(e*p for e,p in probabilities)
    cv = math.fsum(p*((e-mean)/(KB*t))**2 for e,p in probabilities)
    return z,mean,cv


def check_sum(raw,levels):
    t = float(raw["T"])
    z,ep,cv = moments(t,levels)
    # Positive Julia sums in table order vs Python fsum. Allow one ulp
    # per level for the sum, products and divisions in the mean.
    for k,expected in (("Z",z),("ep",ep)):
        assert abs(float(raw[k])-expected)<=len(levels)*math.ulp(expected)
    return z,ep,cv


def thermal(janaf,folder,levels):
    inputs = list(records(janaf))
    assert [float(x["T"]) for x in inputs]==list(range(1800,5001,100))
    for std,row in zip(inputs,records(folder/"ideal.csv"),strict=True):
        t = float(row["T"])
        assert t==float(std["T"])
        z,ep,cv = check_sum(row,levels)
        za,ea,_ = moments(t,H_LEVELS)
        k = math.exp(float(row["logK"]))
        dlog = float(row["dlog"])
        # Two independent differentiations. Boltzmann moments vs the
        # solver's automatic derivatives at vanishing densities.
        expected = dissociation_constant(t,z)*(za/4)**2
        slope = 1.5+(D0+2*ea-ep)/(KB*t)
        for a,b in ((k,expected),(dlog,slope),(float(row["cv"]),cv)):
            assert abs(a-b)<=len(levels)*math.ulp(b)
        ref = standard(std)
        enthalpy = R*t*(1+dlog)
        cp = (2.5+cv)*R
        yield dict(model=folder.name,T_K=t,K_cm3=k,janaf_cm3=ref,relative_K=k/ref-1,
                   dH_J_mol=enthalpy,relative_dH=enthalpy/(2000*float(std["H_kJ_mol"]))-1,
                   Cp_J_mol_K=cp,relative_Cp=cp/float(std["Cp_H2"])-1)


def core(root,levels,states):
    cycle = records(root/"cycle96/cycle.csv")
    errors = records(root/"cycle96/rounding.csv")
    trials = [records(root/name/"core.csv") for name in levels]
    for state,source,err,a,b in zip(states,cycle,errors,*trials,strict=True):
        t,n = state["T_K"],state["nH_tot"]
        assert state["step"]==int(a["step"])==int(b["step"])==int(source["step"])==int(err["step"])
        assert float(a["T"])==float(b["T"])==t and a["logK"]==err["logK"]
        H,H2,He = (float(a[k]) for k in ("nH","nH2","nHe"))
        assert all(a[k]==b[k] for k in ("nH","nH2","nHe"))
        assert (H,H2)==(float(source["nH"]),float(source["nH2"]))
        z1,e1,_ = check_sum(a,levels["native"])
        z2,e2,_ = check_sum(b,levels["racppk"])
        k,k2 = (math.exp(float(row["logK"])) for row in (a,b))
        # At identical density and T, the occupation factor is common.
        assert abs(k2/k-z1/z2)<=len(levels["racppk"])*math.ulp(z1/z2)
        slope,eq = neutral_mode(t,H,H2,He,k)
        _,other = neutral_mode(t,H,H2,He,k2)
        assert slope<0
        pool = H+2*H2
        # Both molecules currently use the same excitation model.
        excitation = (H2+float(source["nHD"]))*(e2-e1)
        yield dict(step=state["step"],T_K=t,nH_tot=n,neutral_cm3=pool,K_cm3=k,
                   K_over_pool=k/pool,Q_over_K=H**2/(H2*k),xH2=state["xH2"],
                   root=2*eq/n,root_racppk=2*other/n,delta_K_fraction=k2/k-1,
                   delta_ep_erg=e2-e1,delta_excitation_erg_cm3=excitation,
                   relax_s=-1/slope,dt_s=state["dt_s"],
                   h2_net=state["h2_net"],h2_three=state["h2_three"],
                   hd_exchange=state["exchange"])


def verify(root,prior,lit,janaf,dunham,out):
    cloud = root/"r96"
    for f in ("provenance.json","boundary.toml","config.toml","ck/ck_000000439.h5"):
        assert file_digest(cloud/f)==file_digest(prior/f)
    states,work = audit(root,96)
    assert (work["first"],work["last"])==(439,496)
    levels = dict(native=read_eos(dunham),racppk=read_states(lit))
    out.mkdir()
    save(out/"work.csv",[work])
    save(out/"thermal.csv",(r for name,data in levels.items()
                            for r in thermal(janaf,root/name,data)))
    save(out/"core.csv",core(root,levels,states))
    measurements,profiles = measure_trials(cloud,root,496,tuple(levels),"h2_level_response.jl",
                                           solver=SOLVERS[96])
    save(out/"response.csv",measurements)
    save(out/"profiles.csv",profiles)


if __name__=="__main__":
    if not __debug__:
        raise ValueError("Enable assertions")
    verify(*map(Path,sys.argv[1:]))
