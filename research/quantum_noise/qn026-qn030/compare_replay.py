import json
import math
import sys

from pathlib import Path

old = json.loads(Path(sys.argv[1]).read_text())
new = json.loads(Path(sys.argv[2]).read_text())

qn = old["checkpoint"]

assert new["checkpoint"] == qn
assert old["status"] == new["status"] == "PASS"

# Exact witness-dependent bounds are recomputed by QN030.
# Their rational representations may legitimately differ
# if a fresh optimizer finds a slightly different witness.

variable_fields = {
    "sweeps",
    "twirl_sweeps",
    "exact_improvement_lower",
    "robust_improvement_lower_exact",
    "twirled_schedule_advantage_exact_lower",
    "robust_twirl_advantage_exact_lower",
    "success_improvement_exact_lower",
    "robust_improvement_exact_lower"
}

def compare(x,y,path=()):

    if path and qn!="QN028":
        if path[-1] in variable_fields:
            return

    if isinstance(x,dict):
        assert isinstance(y,dict)
        assert set(x)==set(y),path

        for k in x:
            compare(x[k],y[k],path+(k,))

    elif isinstance(x,list):
        assert isinstance(y,list)
        assert len(x)==len(y),path

        for i,(a,b) in enumerate(zip(x,y)):
            compare(a,b,path+(str(i),))

    elif isinstance(x,float):
        assert isinstance(y,(float,int))

        atol = 1e-12 if qn=="QN028" else 1e-7

        assert math.isclose(
            x,y,rel_tol=1e-8,abs_tol=atol
        ),(path,x,y)

    else:
        assert x==y,(path,x,y)

compare(old,new)

cases_key = "cases" if qn=="QN028" else "results"

for name,x in old[cases_key].items():

    y = new[cases_key][name]

    for field in (
        "robust_improvement_lower",
        "robust_twirl_advantage_lower",
        "robust_gain_lower"
    ):
        if field in x and x[field]>0:
            assert y[field]>=0.9*x[field],(
                qn,name,field,x[field],y[field]
            )

if old==new:
    print(qn+": EXACT REFERENCE REPLAY")

else:
    print(qn+": CERTIFIED QUANTITATIVE REPLAY")
