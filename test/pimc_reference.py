"""Read Table I of Militzer & Ceperley, arXiv:physics/0101079v1, page 8."""
import hashlib
from pathlib import Path
import re
import subprocess
import sys
from check_mixed_lw import save

HASH="908762b2b238425824ebbc9bdc4520feacb9a520143ec0e74bbd505bab4b1333"


def samples(pdf,*,clusters=False):
    assert hashlib.sha256(pdf.read_bytes()).hexdigest()==HASH
    page=subprocess.check_output(["pdftotext","-layout","-f","8","-l","8",pdf,"-"],text=True)
    text=page.replace("–","-").replace("−","-").replace("∗"," ")
    row=re.compile(r"\b(\d+\.\d)\s+(\d{1,3})\s+(\d{3})\s+"
                   r"(\d+\.\d+)\s+\((\d+)\)\s+(-?\d+\.\d+)\s+\((\d+)\)"
                   r"(?:\s+([01]\.\d\d)\s+([01]\.\d\d)\s+([01]\.\d\d)\s+\d\.\d{3})?")
    def uncertainty(value,digits):
        return int(digits)/10**len(value.split(".")[1])
    # One energy value wraps to a second line below a superscript.
    for rs,a,b,p,sp,e,se,hp,h,m in row.findall(text):
        state=dict(rs=float(rs),T=int(a+b),P=float(p),sP=uncertainty(p,sp),
                   E=float(e),sE=uncertainty(e,se))
        if clusters:
            # The highest T has no cluster probabilities. Do not
            # interpret blanks or the unlisted fraction as H₂⁺.
            assert bool(hp)==(state["T"]!=250000)
            if hp:
                state.update(Hp=float(hp),H=float(h),H2=float(m))
        yield state


if __name__=="__main__":
    if not __debug__ or len(sys.argv)!=3:
        raise SystemExit("Expected PIMC_PDF NEW_CSV")
    data=list(samples(Path(sys.argv[1])))
    expected=[(rs,t) for rs in (14.,10.,6.,4.,3.,2.6)
              for t in (250000,125000,62500,31250,15625,10000,7812,5000) if rs>=4 or t>=10000]
    assert [(r["rs"],r["T"]) for r in data]==expected
    save(Path(sys.argv[2]),data)
