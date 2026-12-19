"""Check saved states and the one intended configuration change outside Julia."""
from pathlib import Path
import subprocess
import sys

from cloud_spectrum import check
from compare_cloud_states import checkpoint_config, read


def verify(original, reference, native):
    subprocess.run(["h5diff", "-q", original / "ck/ck_000001652.h5",
                    native / "control/trial-1652.h5"], check=True)
    for n in (1, 2, 4):
        before, after = (d / f"n{n}" for d in (reference, native))
        for file in ("radiation.csv", "sequence.csv"):
            check((before / file).read_bytes() == (after / file).read_bytes(), f"Changed {n} {file}")
        for step in range(1652, 1652 + n):
            for label in ("tr", "trial"):
                name = f"{label}-{step}.h5"
                a, b = before / name, after / name
                for group in ("/state", "/meta", "/controller"):
                    subprocess.run(["h5diff", "-q", a, b, group, group], check=True)
                cfg, at, x = read(a, precise=True)
                actual, bt, y = read(b, precise=True)
                expected = checkpoint_config(cfg)
                key = "compensated_atomic_lines"
                check(key not in expected["solver"], "Expected a legacy checkpoint")
                expected["solver"][key] = True
                check(expected == checkpoint_config(actual) and at == bt and x == y,
                      f"Changed configuration, time or profile in n={n} {name}")
        print(f"Verified {2*n} stages for n={n}")


if __name__ == "__main__":
    verify(*map(Path, sys.argv[1:]))
