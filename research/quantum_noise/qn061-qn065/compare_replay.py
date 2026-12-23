"""Compare every JSON field; exact certificates are never rounded."""
import json, math, sys
from pathlib import Path

reference, replay = map(Path, sys.argv[1:3])
a=json.loads(reference.read_text())
b=json.loads(replay.read_text())
floats=0
nonidentical_floats=0

def fail(path, msg):
    raise SystemExit(f"REVIEW: {path}: {msg}")

def compare(a,b,path="$"):
    global floats,nonidentical_floats
    if isinstance(a,dict):
        if not isinstance(b,dict) or a.keys()!=b.keys():
            fail(path,"object keys/type differ")
        for k in a:
            compare(a[k],b[k],path+"."+k)
    elif isinstance(a,list):
        if not isinstance(b,list) or len(a)!=len(b):
            fail(path,"array length/type differs")
        for i,(x,y) in enumerate(zip(a,b)):
            compare(x,y,f"{path}[{i}]")
    elif type(a) is float:
        if type(b) is not float or not all(map(math.isfinite,(a,b))):
            fail(path,"nonfinite value or numeric type differs")
        floats+=1
        if a!=b:
            nonidentical_floats+=1
        if not math.isclose(a,b,rel_tol=1e-10,abs_tol=1e-12):
            fail(path,f"numeric mismatch {a!r} vs {b!r}")
    elif type(a) is not type(b) or a!=b:
        fail(path,f"exact mismatch {str(a)[:120]!r} vs {str(b)[:120]!r}")

compare(a,b)
if a.get("status")!="PASS":
    fail("$","reference is not PASS")
if nonidentical_floats:
    print(f"{a['checkpoint']}: exact fields match; "
          f"{nonidentical_floats}/{floats} floating fields within tolerance")
else:
    print(f"{a['checkpoint']}: exact reference JSON replay")
