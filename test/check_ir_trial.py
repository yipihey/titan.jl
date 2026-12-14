"""Check exact clocks, signed interval ledgers and reconstructed IR force."""
import argparse
import csv
import math
from pathlib import Path
import sys


def rows(path):
    with path.open() as f:
        return list(csv.DictReader(f))


def clock(row, stem="time"):
    return float(row[stem+"_s"]), float(row[stem+"_lo_s"])


def check(folder, *, weighted=False):
    radius = {int(r["face"]):r["radius_cm"] for r in rows(folder.parent/"faces.csv")}
    samples = rows(folder/"resolution.csv")
    trial = rows(folder/"substeps.csv")
    control = {r["step"]: r for r in rows(folder.parent/"replays.csv")}
    storage = {(r["step"],r["model"]):r for r in rows(folder/"storage.csv")}
    faces = rows(folder/"faces.csv")
    if weighted:
        assert faces and all("stored" in row for row in faces)
        minima = rows(folder/"intensities.csv")
        assert [(r["step"],r["state"]) for r in minima] == [
            (r["step"],point) for r in samples
            for point in (("midpoint","tr_end","end") if int(r["accepted"])==1 else ("end",))]
        for r in minima:
            assert 0 < float(r["min_mean"]) < math.inf
            assert 0 <= float(r["min_intensity"]) < math.inf
    assert [r["step"] for r in samples] == list(control)
    for end in samples:
        k = end["step"]
        ref = control[k]
        matched = [r for r in trial if r["step"]==k]
        assert int(end["accepted"]) == len(matched)
        assert clock(end)==clock(ref)==clock(matched[-1])
        current = clock(ref,"from")
        for step in matched:
            assert step["mode"]=="trbdf2" and current==clock(step,"from")
            assert current < clock(step) <= clock(ref)
            current = clock(step)
        for key in ("escaped_erg","imbalance"):
            target = "imbalance_erg" if key=="imbalance" else key
            assert sum(float(r[key]) for r in matched) == float(end[target])
        for name,record in (("trial",end),("control",ref)):
            r = storage[k,name]
            assert (float(r["time"]),float(r["time_lo"]))==clock(ref)
            assert r["T"]==record["T"] and r["rho"]==record["rho"]
        records = [r for r in faces if r["step"]==k]
        if len(matched)>1:
            assert not records
            continue
        assert len(records)==2*99
        for i in (1,13):
            row, = (f for f in records if f["point"]=="bdf" and int(f["face"])==i)
            assert row["all_radiation"] == storage[k,"trial"]["rad"+str(i)]
        for row in records:
            force = float(row["comoving"])*float(row["opacity"])/2.99792458e10
            assert force == float(row["force"])
            # Subtract independently integrated angular and moment
            # storage. Allow accumulated roundoff from sums over the
            # projected annuli, in units of the local energy density.
            terms = [float(row[key]) for key in ("carry","leakage","equation")]
            moment = float(row["moment"])
            gap = moment - float(row["angular"])
            assert abs(gap-math.fsum(terms)) <= 2*100*sys.float_info.epsilon*abs(moment)
            if "stored" in row:
                scale = 2*100*sys.float_info.epsilon*abs(moment)
                stored, shift = float(row["stored"]), float(row["shift"])
                assert abs(stored-float(row["angular"])-shift) <= scale
                assert abs(shift-float(row["leakage"])) <= scale
                assert abs(moment-stored-terms[0]-terms[2]) <= scale
                if weighted:
                    # I/J weighting preserves K/J even when stored
                    # and moment have an inherited difference.
                    assert abs(float(row["f_solve"])-float(row["f_history"])) <= 2*100*sys.float_info.epsilon
                else:
                    # Adding an isotropic increment preserves K-J/3.
                    solve = moment*(float(row["f_solve"])-1/3)
                    history = stored*(float(row["f_history"])-1/3)
                    assert abs(solve-history) <= scale
            if float(row["weight"])==0 and int(row["face"]) in radius:
                # Residual in unscaled acceleration units. Subtraction
                # in the two expressions can lose the smallest bits.
                area = 4*math.pi*float(radius[int(row["face"])])**2
                a = float(row["residual"])*area/(2.99792458e10*float(row["mass"]))
                scale = max(abs(float(row[key])) for key in ("force","gradient","inertia"))
                assert abs(a-float(row["moment_error"])) <= 16*math.ulp(scale)
    print(f"Verified {len(samples)} intervals, {len(trial)} substeps and {len(faces)} stage faces")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder",type=Path)
    parser.add_argument("--weighted",action="store_true")
    args = parser.parse_args()
    check(args.folder,weighted=args.weighted)
