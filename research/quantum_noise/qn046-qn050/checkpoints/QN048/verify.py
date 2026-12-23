from collections import defaultdict
from fractions import Fraction as F
from itertools import product
from pathlib import Path
import json
import sys

ROOT = Path(__file__).resolve().parents[1]

sys.path.insert(
    0,
    str(ROOT / "QN046")
)

from verify import (
    primitive_compile,
    bv,
    dj,
    grover,
    ghz
)

WEIGHTS = (0, 1, 4)


def multiply(A, B):
    """
    Pauli representation:
    i^phase X^x Z^z
    """

    x, z, h = A
    y, w, k = B

    return (
        x ^ y,
        z ^ w,
        (h+k+2*(z & y).bit_count()) % 4
    )


def conjugate(P, gate):
    """Exact adjoint Clifford conjugation."""

    x, z, phase = P

    op, a, *tail = gate

    xa = (x >> a) & 1
    za = (z >> a) & 1

    if op == "H":

        if xa != za:
            x ^= 1 << a
            z ^= 1 << a

        phase += 2*xa*za

    elif op == "X":

        phase += 2*za

    elif op == "Z":

        phase += 2*xa

    elif op == "CZ":

        b = tail[0]

        xb = (x >> b) & 1

        z ^= (xa << b) | (xb << a)

        phase += 2*xa*xb

    else:
        raise ValueError(gate)

    return x, z, phase % 4


def observable(metric, m):
    """
    Expand the algorithm success projector
    into exact Pauli terms.
    """

    kind, value = metric

    if kind in ("target", "nonzero"):

        mask, target = (
            value
            if kind == "target"
            else (value, 0)
        )

        bits = [
            j for j in range(m)
            if (mask >> j) & 1
        ]

        terms = []

        for flags in product(
            (0, 1),
            repeat=len(bits)
        ):

            z = sum(
                flag << j
                for j, flag in zip(bits, flags)
            )

            sign = (-1)**(
                (z & target).bit_count()
            )

            terms.append((
                (0, z, 0),
                F(sign, 1 << len(bits))
            ))

        if kind == "nonzero":

            terms = [
                ((0, 0, 0), F(1))
            ] + [
                (P, -c)
                for P, c in terms
            ]

        return terms

    if kind == "ghz":

        generators = [
            ((1 << m)-1, 0, 0)
        ] + [
            (0, 1 | (1 << j), 0)
            for j in range(1, m)
        ]

        P = [(0, 0, 0)]

        for G in generators:

            P += [
                multiply(A, G)
                for A in P
            ]

        return [
            (A, F(1, 1 << m))
            for A in P
        ]

    raise ValueError(metric)


def score_poly(m, pulses, metric):
    """
    Exact backward Pauli propagation.

    Score polynomial P(t,u):

    t = environmental dephasing attenuation
    u = additional control dephasing attenuation
    """

    out = defaultdict(F)

    for P, c in observable(metric, m):

        a = 0
        b = 0

        for gate in reversed(pulses):

            x, _, _ = P

            a += x.bit_count()

            if gate[0] in ("H", "X"):

                b += (x >> gate[1]) & 1

            P = conjugate(P, gate)

        x, _, phase = P

        if not x:

            assert phase % 2 == 0

            out[a, b] += c*((-1)**(phase//2))

    return {
        ab: v
        for ab, v in out.items()
        if v
    }


def evaluate(P, t, u):

    return sum(
        (
            c*t**a*u**b
            for (a, b), c in P.items()
        ),
        F(0)
    )


def circuits():

    out = []

    for target in range(4):

        circuit, metric = grover(target)

        out.append((
            "grover",
            f"target_{target}",
            2,
            circuit,
            metric
        ))

    for secret in range(8):

        circuit, metric = bv(3, secret)

        out.append((
            "bernstein_vazirani",
            f"secret_{secret}",
            4,
            circuit,
            metric
        ))

    for secret in range(4):

        for offset in (0, 1):

            circuit, metric = dj(
                2,
                secret,
                offset
            )

            out.append((
                "deutsch_jozsa",
                f"affine_{secret}_{offset}",
                3,
                circuit,
                metric
            ))

    for n in (2, 3, 5):

        circuit, metric = ghz(n)

        out.append((
            "ghz",
            f"ghz_{n}",
            n,
            circuit,
            metric
        ))

    return out


def polynomial_bounds(P, t, u, maximum):
    """
    Rigorous signed-monomial interval bound
    for nonnegative attenuation parameters.
    """

    assert 0 <= t[0] <= t[1] <= 1
    assert 0 <= u[0] <= u[1] <= 1

    lo = F(0)
    hi = F(0)

    for (a, b), c in P.items():

        v0 = t[0]**a*u[0]**b
        v1 = t[1]**a*u[1]**b

        lo += min(c*v0, c*v1)
        hi += max(c*v0, c*v1)

    return (
        max(F(0), lo),
        min(F(maximum), hi)
    )


def cost(R, side, w):

    return (
        R[side+"_qubit_slots"]
        + w*R[side+"_modeled_control_terms"]
    )


def mean_margin(P, R, point):

    p, alpha, r, w = point

    raw = evaluate(
        P,
        1-2*p,
        F(1)
    )

    enc = evaluate(
        P,
        1-4*p*(1-alpha),
        1-2*r
    )

    return (
        enc*cost(R, "raw", w)
        - raw*cost(R, "encoded", w)
    )


def interval_margin(P, R, box):

    (
        (p0, p1),
        (a0, a1),
        (r0, r1),
        (w0, w1)
    ) = box

    raw = polynomial_bounds(
        P,
        (1-2*p1, 1-2*p0),
        (F(1), F(1)),
        R["instances"]
    )

    enc = polynomial_bounds(
        P,
        (
            1-4*p1*(1-a0),
            1-4*p0*(1-a1)
        ),
        (1-2*r1, 1-2*r0),
        R["instances"]
    )

    # The true margin is affine in the
    # cost-weight parameter.

    lows = []
    highs = []

    for w in {w0, w1}:

        Cr = cost(R, "raw", w)
        Ce = cost(R, "encoded", w)

        lows.append(
            enc[0]*Cr-raw[1]*Ce
        )

        highs.append(
            enc[1]*Cr-raw[0]*Ce
        )

    return min(lows), max(highs)


def witness(P, R, box):

    positive = None
    negative = None

    corners = list(product(*[
        sorted(set(interval))
        for interval in box
    ]))

    corners.append(tuple(
        (a+b)/2
        for a, b in box
    ))

    for point in corners:

        v = mean_margin(
            P,
            R,
            point
        )

        if v > 0 and positive is None:
            positive = (point, v)

        if v < 0 and negative is None:
            negative = (point, v)

        if positive and negative:
            break

    return positive, negative


def wjson(w):

    return {
        "parameters_p_alpha_r_weight": [
            str(x) for x in w[0]
        ],

        "exact_margin":
            str(w[1]),
    }


def certify_box(P, R, box, budget=256):
    """
    Adaptive exact interval covering.

    Only certify a decision if the entire
    uncertainty box has a consistent sign.
    """

    assert all(a <= b for a, b in box)

    assert (
        0 <= box[0][0]
        <= box[0][1]
        <= F(1, 4)
    )

    assert 0 <= box[1][0] <= box[1][1] <= 1

    assert (
        0 <= box[2][0]
        <= box[2][1]
        <= F(1, 2)
    )

    assert box[3][0] >= 0

    widths = [
        b-a for a, b in box
    ]

    stack = [box]

    leaves = []

    nodes = 0

    pos = None
    neg = None

    while stack and nodes < budget:

        B = stack.pop()

        lo, hi = interval_margin(
            P,
            R,
            B
        )

        nodes += 1

        if lo > 0 or hi < 0:

            leaves.append((lo, hi))

            mid = tuple(
                (a+b)/2
                for a, b in B
            )

            v = mean_margin(P, R, mid)

            assert lo <= v <= hi

            if v > 0 and pos is None:
                pos = (mid, v)

            if v < 0 and neg is None:
                neg = (mid, v)

        else:

            p, n = witness(P, R, B)

            if p and pos is None:
                pos = p

            if n and neg is None:
                neg = n

            if not (pos and neg):

                axes = [
                    j
                    for j, (a, b) in enumerate(B)
                    if a < b
                ]

                if not axes:

                    return {
                        "status": "INCONCLUSIVE_TIE",

                        "nodes": nodes,

                        "certified_leaves":
                            len(leaves),
                    }

                j = max(
                    axes,
                    key=lambda i: (
                        (B[i][1]-B[i][0])/widths[i]
                    )
                )

                a, b = B[j]

                mid = (a+b)/2

                left = list(B)
                right = list(B)

                left[j] = (a, mid)
                right[j] = (mid, b)

                stack.extend([
                    tuple(left),
                    tuple(right)
                ])

        if pos and neg:

            return {
                "status": "AMBIGUOUS",

                "nodes": nodes,

                "encoded_preferred_witness":
                    wjson(pos),

                "raw_preferred_witness":
                    wjson(neg),
            }

    if stack:

        return {
            "status": "INCONCLUSIVE_BUDGET",

            "nodes": nodes,

            "certified_leaves":
                len(leaves),

            "unresolved_boxes":
                len(stack),
        }

    lo = min(
        a for a, _ in leaves
    )

    hi = max(
        b for _, b in leaves
    )

    assert lo > 0 or hi < 0

    return {

        "status": (
            "ENCODED_CERTIFIED"
            if lo > 0
            else "RAW_CERTIFIED"
        ),

        "nodes": nodes,

        "certified_leaves":
            len(leaves),

        "exact_global_margin_lower":
            str(lo),

        "exact_global_margin_upper":
            str(hi),
    }


def box(*intervals):

    return tuple(
        tuple(F(x) for x in it)
        for it in intervals
    )


def main():

    prior = json.loads(
        (
            ROOT / "QN047" / "verification.json"
        ).read_text()
    )

    assert prior["checkpoint"] == "QN047"
    assert prior["status"] == "PASS"

    Ps = {}

    family_P = defaultdict(
        lambda: defaultdict(F)
    )

    for family, name, m, circuit, metric in circuits():

        P = score_poly(
            m,
            primitive_compile(circuit),
            metric
        )

        assert evaluate(
            P, F(1), F(1)
        ) == 1

        Ps[family, name] = P

        for ab, c in P.items():

            family_P[family][ab] += c

    resources = defaultdict(
        lambda: defaultdict(int)
    )

    for r in prior["instance_resources"]:

        R = resources[r["algorithm"]]

        R["instances"] += 1

        for side in ("raw", "encoded"):

            for field in (
                "qubit_slots",
                "modeled_control_terms"
            ):

                key = side+"_"+field

                R[key] += r[key]

    # Independent exact crosscheck against
    # every QN047 algorithm configuration.

    checks = 0

    for grid in prior["grid"].values():

        p = F(grid["physical_marginal_p"])

        alpha = F(
            grid["shared_flip_fraction_alpha"]
        )

        r = F(
            grid["extra_control_error_per_additional_term"]
        )

        for record in grid["individual"]:

            P = Ps[
                record["algorithm"],
                record["instance"]
            ]

            raw = evaluate(
                P,
                1-2*p,
                F(1)
            )

            enc = evaluate(
                P,
                1-4*p*(1-alpha),
                1-2*r
            )

            assert raw == F(record["raw_score"])

            assert enc == F(record["encoded_score"])

            checks += 1

    assert checks == prior[
        "instance_configurations_evaluated"
    ]

    # Continuous uncertainty regions.

    plans = [

        (
            "weak_noise_grover",
            "grover",

            box(
                ("0", "1/100"),
                ("0", "1"),
                ("0", "1/20"),
                ("0", "4")
            ),

            256,
            "RAW_CERTIFIED"
        ),

        (
            "strong_shared_grover",
            "grover",

            box(
                ("1/10", "1/10"),
                ("19/20", "1"),
                ("0", "1/100"),
                ("0", "4")
            ),

            256,
            "ENCODED_CERTIFIED"
        ),

        (
            "strong_shared_bv",
            "bernstein_vazirani",

            box(
                ("9/100", "11/100"),
                ("19/20", "1"),
                ("0", "1/100"),
                ("0", "4")
            ),

            256,
            "ENCODED_CERTIFIED"
        ),

        (
            "strong_shared_ghz",
            "ghz",

            box(
                ("1/10", "1/10"),
                ("99/100", "1"),
                ("0", "1/100"),
                ("0", "1")
            ),

            256,
            "ENCODED_CERTIFIED"
        ),

        (
            "dj_overhead",
            "deutsch_jozsa",

            box(
                ("9/100", "11/100"),
                ("0", "1"),
                ("0", "1/20"),
                ("0", "4")
            ),

            256,
            "RAW_CERTIFIED"
        ),

        (
            "uncertain_correlation",
            "grover",

            box(
                ("1/10", "1/10"),
                ("3/4", "1"),
                ("0", "0"),
                ("1", "1")
            ),

            256,
            "AMBIGUOUS"
        ),

        (
            "equal_noise_adaptive_cover",
            "grover",

            box(
                ("1/50", "1/10"),
                ("1/2", "1/2"),
                ("0", "0"),
                ("1", "1")
            ),

            256,
            "RAW_CERTIFIED"
        ),

        (
            "budget_control",
            "grover",

            box(
                ("1/50", "1/10"),
                ("1/2", "1/2"),
                ("0", "0"),
                ("1", "1")
            ),

            1,
            "INCONCLUSIVE_BUDGET"
        ),
    ]

    results = {}

    for name, family, B, budget, expected in plans:

        R = resources[family]

        P = dict(family_P[family])

        result = certify_box(
            P,
            R,
            B,
            budget
        )

        assert result["status"] == expected, (
            name,
            result
        )

        result["algorithm"] = family

        result["parameter_box_p_alpha_r_weight"] = [
            [str(a), str(b)]
            for a, b in B
        ]

        results[name] = result

        print(name, result)

    assert results[
        "equal_noise_adaptive_cover"
    ]["nodes"] > 1

    report = {

        "checkpoint": "QN048",

        "status": "PASS",

        "independent_polynomial_reference_matches":
            checks,

        "algorithm_instances":
            len(Ps),

        "total_stored_polynomial_terms":
            sum(map(len, Ps.values())),

        "scope": (
            "specified Clifford circuits, "
            "phase-noise model, and QN047 resource proxy"
        ),

        "exact_rational_arithmetic": True,

        "continuous_parameter_box_certification": True,

        "state_vector_or_density_matrix_constructed":
            False,

        "non_Clifford_generalization_claim": False,

        "hardware_advantage_claim": False,

        "physical_validation_claim": False,

        "polynomial_witnesses": {

            family+"/"+name: [

                {
                    "environment_exponent": a,

                    "control_exponent": b,

                    "coefficient": str(c)
                }

                for (a, b), c in sorted(P.items())
            ]

            for (family, name), P in Ps.items()
        },

        "results": results,
    }

    Path("verification.json").write_text(
        json.dumps(report, indent=2)+"\n"
    )

    print(
        "Independent exact reference matches:",
        checks
    )

    print(
        "Stored score polynomial terms:",
        report["total_stored_polynomial_terms"]
    )

    print(
        "\nPASS: QN048 — "
        "Exact robust geometry selection"
    )


if __name__ == "__main__":
    main()
