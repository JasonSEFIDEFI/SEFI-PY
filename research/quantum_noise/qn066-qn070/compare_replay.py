"""Compare original and isolated replay; exact certificates must match."""
import json,math,sys
from pathlib import Path

def reject_constant(s):
    raise ValueError("Nonfinite JSON constant: "+s)
def unique(pairs):
    d={}
    for k,v in pairs:
        if k in d:raise ValueError("Duplicate JSON key: "+k)
        d[k]=v
    return d
def load(p):
    return json.loads(Path(p).read_text(),parse_constant=reject_constant,
                      object_pairs_hook=unique)

def compare(a,b,q,path=()):
    assert type(a) is type(b),f"type mismatch {path}"
    if isinstance(a,dict):
        assert a.keys()==b.keys(),f"keys mismatch {path}"
        for k in a:compare(a[k],b[k],q,path+(k,))
    elif isinstance(a,list):
        assert len(a)==len(b),f"length mismatch {path}"
        for i,(x,y) in enumerate(zip(a,b)):compare(x,y,q,path+(str(i),))
    elif isinstance(a,float):
        assert math.isfinite(a) and math.isfinite(b),f"nonfinite {path}"
        # QN066-QN067 contain numerical presentations of exact
        # algebraic quantities. QN068-QN070 use deterministic Fraction
        # conversions; require even the numeric forms to match.
        if q in ("QN066","QN067"):
            assert math.isclose(a,b,rel_tol=1e-12,abs_tol=1e-14),f"numeric mismatch {path}: {a} != {b}"
        else:
            assert a==b,f"numeric mismatch {path}: {a} != {b}"
    else:
        assert a==b,f"exact mismatch {path}"

q=sys.argv[1]
a,b=map(load,sys.argv[2:])
assert a["checkpoint"]==b["checkpoint"]==q
assert a["status"]==b["status"]=="PASS"
assert a["physical_validation_claim"] is b["physical_validation_claim"] is False
compare(a,b,q)
print(q+": isolated reference replay verified (exact certificates)")
