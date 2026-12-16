"""Generate the two limiting electronic-ground-state H2+ spectra for Julia."""
import sys
from pathlib import Path

from check_hot_ions import bounds
from check_scatter_window import save


def limiting_levels(directory):
    for (high,g),(low,h) in zip(*bounds(directory),strict=True):
        assert high>=low>=0 and g==h
        yield dict(high_erg=high,low_erg=low,g=g)


if __name__=="__main__":
    if not __debug__ or len(sys.argv)!=3:
        raise SystemExit("Expected TABLES NEW_CSV")
    save(Path(sys.argv[2]),list(limiting_levels(Path(sys.argv[1]))))
