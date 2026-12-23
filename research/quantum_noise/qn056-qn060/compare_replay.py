import json
import math
import sys
from pathlib import Path

ROUND = {
    "numerical_max_preparation_error",
    "max_state_preparation_error",
    "max_readout_probability_error"
}

def compare(a,b,path=()):

    assert type(a) is type(b), (
        f"type mismatch {path}"
    )

    if isinstance(a,dict):

        assert a.keys()==b.keys(), (
            f"keys mismatch {path}"
        )

        for k in a:
            compare(a[k],b[k],path+(k,))

    elif isinstance(a,list):

        assert len(a)==len(b), (
            f"length mismatch {path}"
        )

        for i,(x,y) in enumerate(zip(a,b)):
            compare(x,y,path+(str(i),))

    elif path and path[-1] in ROUND:

        assert isinstance(a,float)
        assert isinstance(b,float)

        assert math.isfinite(a)
        assert math.isfinite(b)

        assert 0<=a<1e-12
        assert 0<=b<1e-12

    else:

        assert a==b, (
            f"value mismatch {path}: {a!r} != {b!r}"
        )

a,b=(
    json.loads(Path(p).read_text())
    for p in sys.argv[1:]
)

assert a["checkpoint"]==b["checkpoint"]
assert a["status"]==b["status"]=="PASS"

assert (
    a["physical_validation_claim"]
    is b["physical_validation_claim"]
    is False
)

compare(a,b)

print(a["checkpoint"]+": reference replay verified")
