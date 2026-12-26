"""Compare the Run 110 tracer trial with the original equal-clock refinements."""
from pathlib import Path
import sys

from compare_cloud_states import read
from compare_line_profiles import write_table


def compare(root,control,trial):
    cfg,start,initial = read(root/"ck/ck_000000768.h5",precise=True)
    _,finish,reference = read(root/"ck/ck_000000769.h5",precise=True)
    if not start < finish or len(initial["T"])!=209:
        raise ValueError("Expected Run 110 at step 768")

    def changes(state):
        return sum(state[key][k]!=initial[key][k] for k in range(199,209)
                   for key in ("Y_nuc_1","Y_nuc_2","Y_nuc_4"))

    for n in (1,2):
        def endpoint(folder):
            c,clock,state = read(folder/f"bins-{n}.h5",precise=True)
            if c!=cfg or clock!=finish or state["r"]!=initial["r"]:
                raise ValueError("Incompatible endpoint")
            return state
        a,b = endpoint(control),endpoint(trial)
        if n==1 and a!=reference:
            raise ValueError("Control does not reproduce step 769")

        def worst(key):
            return max(abs(x-y)/(1 if key=="x_chem" else x)
                       for x,y in zip(a[key],b[key],strict=True))

        yield dict(bins=n,changed_control=changes(a),changed_trial=changes(b),
                   max_rel_T=worst("T"),max_rel_rho=worst("rho"),max_abs_chem=worst("x_chem"))


if __name__=="__main__":
    write_table(sys.stdout,list(compare(*map(Path,sys.argv[1:]))))
