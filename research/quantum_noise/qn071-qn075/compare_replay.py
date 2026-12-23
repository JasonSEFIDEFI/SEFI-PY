"""Exact JSON-value comparison; ordinary decimal numbers are parsed exactly."""
from decimal import Decimal
from pathlib import Path
import json,sys

def load(p): return json.loads(Path(p).read_text(),parse_float=Decimal)

def differences(a,b,path="$"):
    if type(a) is not type(b):
        yield (path,type(a).__name__,type(b).__name__)
    elif isinstance(a,dict):
        for key in sorted(set(a)|set(b)):
            if key not in a:yield (path+"."+key,"<missing>",repr(b[key])[:200])
            elif key not in b:yield (path+"."+key,repr(a[key])[:200],"<missing>")
            else:yield from differences(a[key],b[key],path+"."+key)
    elif isinstance(a,list):
        if len(a)!=len(b):yield (path+".length",len(a),len(b))
        for i,(x,y) in enumerate(zip(a,b)):
            yield from differences(x,y,path+f"[{i}]")
    elif a!=b:
        yield (path,repr(a)[:200],repr(b)[:200])

if __name__=="__main__":
    ref,new,checkpoint=sys.argv[1:]
    a,b=load(ref),load(new)
    if any(x.get("checkpoint")!=checkpoint or x.get("status")!="PASS" for x in (a,b)):
        raise SystemExit("ERROR: reference/replay did not report PASS for "+checkpoint)
    from itertools import islice
    diff=list(islice(differences(a,b),8))
    if diff:
        for path,x,y in diff:print(f"{checkpoint} MISMATCH {path}: reference={x}, replay={y}",file=sys.stderr)
        raise SystemExit(1)
    print(checkpoint+": exact reference JSON replay")
