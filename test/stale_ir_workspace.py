"""Prepare a private copy with a stale workspace revision and valid outer checksum."""
from pathlib import Path
import sys

from check_guarded_lw import contract
from check_stream_closure import digest


def stale(source,folder):
    folder.mkdir()
    name="mixed_ir_workspace.jl"
    expected=contract(source,257,False)
    actual=expected["methods"][name]
    assert actual==digest(Path(__file__).resolve().parents[1]/"scripts"/name)
    data=(source/"checkpoint-257/stream.h5").read_bytes()
    assert data.count(actual.encode())==1
    # Replace only the fixed-size hex string and re-read the complete
    # contract. The negative test must reach the method check.
    replacement="0"*len(actual)
    path=folder/"checkpoint-257"
    path.mkdir()
    file=path/"stream.h5"
    file.write_bytes(data.replace(actual.encode(),replacement.encode()))
    (path/"sha256").write_text(digest(file)+"\n")
    expected["methods"][name]=replacement
    assert expected==contract(folder,257,False)


if __name__=="__main__":
    if not __debug__ or len(sys.argv)!=3:
        raise SystemExit("Expected REUSE NEW_DIRECTORY")
    stale(*map(Path,sys.argv[1:]))
