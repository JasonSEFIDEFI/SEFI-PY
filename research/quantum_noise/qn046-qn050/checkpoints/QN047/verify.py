from fractions import Fraction as F
from pathlib import Path
from collections import defaultdict
import json
import sys

sys.path.insert(
    0,
    str(Path(__file__).resolve().parents[1] / "QN046")
)

from verify import (
    primitive_compile,
    density_step,
    density_success,
    raw_density,
    bv,
    dj,
    grover,
    ghz,
)

RAW_TERMS = {
    "H": 2,
    "X": 1,
    "Z": 1,
    "CZ": 3
}

ENC_TERMS = {
    "H": 3,
    "X": 2,
    "Z": 1,
    "CZ": 3
}

WEIGHTS = (0, 1, 4)


def joint_noise(p, alpha):
    """
    alpha = P(both physical bits flip)/p.

    This is a shared-flip fraction,
    not the Pearson correlation coefficient.
    """

    assert 0 <= p <= F(1, 2)
    assert 0 <= alpha <= 1

    c = alpha*p

    prob = (
        1-2*p+c,
        p-c,
        p-c,
        c
    )

    assert all(x >= 0 for x in prob)
    assert sum(prob) == 1

    # Identical marginal probabilities.
    assert prob[1]+prob[3] == p
    assert prob[2]+prob[3] == p

    # Only odd-parity phase flips damage
    # the protected logical information.

    q = prob[1]+prob[2]

    assert q == 2*p*(1-alpha)

    return prob, q


def encoded_density(m, pulses, q, r):
    """
    q: logical odd-parity phase flip probability.

    r: additional independent logical phase
    error per extra modeled control exposure.
    """

    rho = {(0, 0): 1}
    den = 1

    f = 1-2*q
    h = 1-2*r

    factors = [
        f.numerator**j
        * f.denominator**(m-j)
        for j in range(m+1)
    ]

    assert 0 <= q <= 1
    assert 0 <= r <= F(1, 2)

    for gate in pulses:

        op, a, *_ = gate

        rho = density_step(rho, gate)

        if op == "H":
            den *= 2

        extra = ENC_TERMS[op]-RAW_TERMS[op]

        assert extra in (0, 1)

        out = {}

        for (x, y), value in rho.items():

            diff = x ^ y

            value *= factors[diff.bit_count()]

            if extra:

                value *= (
                    h.numerator
                    if (diff >> a) & 1
                    else h.denominator
                )

            if value:
                out[x, y] = value

        rho = out

        den *= (
            f.denominator**m
            * h.denominator**extra
        )

        assert sum(
            v
            for (x, y), v in rho.items()
            if x == y
        ) == den

    return rho, den


def resource_counts(m, pulses):

    L = len(pulses)

    raw_terms = sum(
        RAW_TERMS[g[0]]
        for g in pulses
    )

    enc_terms = sum(
        ENC_TERMS[g[0]]
        for g in pulses
    )

    # One parallel encoded preparation slot.
    # One ideal final measurement slot.
    # All-zero initialization is supplied.

    return {

        "raw_physical_qubits": m,

        "encoded_physical_qubits": 2*m,

        "matched_algorithm_slots": L,

        "raw_preparation_slots": 0,

        "encoded_preparation_slots": 1,

        "raw_measurement_slots": 1,

        "encoded_measurement_slots": 1,

        "raw_measurement_bits": m,

        "encoded_measurement_bits_if_both_members_read":
            2*m,

        "raw_qubit_slots":
            m*(L+1),

        "encoded_qubit_slots":
            2*m*(L+2),

        "raw_modeled_control_terms":
            raw_terms,

        "encoded_modeled_control_terms":
            enc_terms+m,

        "encoded_extra_term_exposures_during_algorithm":
            enc_terms-raw_terms,
    }


def cost(R, side, weight):

    return (
        R[side+"_qubit_slots"]
        + weight*R[side+"_modeled_control_terms"]
    )


def efficiency(
    raw_score,
    encoded_score,
    raw_cost,
    encoded_cost
):

    # Positive margin means the encoded
    # architecture gives more score per
    # modeled resource unit.

    margin = (
        encoded_score*raw_cost
        - raw_score*encoded_cost
    )

    return {

        "encoded_minus_raw_efficiency_cross_product":
            str(margin),

        "resource_preferred": (
            "ENCODED" if margin > 0
            else "RAW" if margin < 0
            else "TIE"
        ),

        "encoded_over_raw_cost_per_score": (
            str(
                F(encoded_cost, raw_cost)
                * raw_score/encoded_score
            )
            if encoded_score
            else None
        ),
    }


def instances():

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

    return [
        (
            family,
            name,
            m,
            primitive_compile(circuit),
            metric
        )
        for family, name, m, circuit, metric in out
    ]


def main():

    cases = instances()

    counts = []

    base = {}

    # Establish fixed raw references and resource counts.

    for i, (family, name, m, pulses, metric) in enumerate(cases):

        counts.append({

            "algorithm": family,

            "instance": name,

            **resource_counts(m, pulses)
        })

        for p in (
            F(0),
            F(1, 100),
            F(1, 10)
        ):

            rho, den = raw_density(
                m,
                pulses,
                p
            )

            base[i, p] = density_success(
                rho,
                den,
                metric,
                m
            )

    grid = {}

    critical_grid = {}

    evaluated = 0

    for p in (
        F(1, 100),
        F(1, 10)
    ):

        alphas = sorted({
            F(0),
            p,
            F(1, 2),
            F(3, 4),
            F(9, 10),
            F(1)
        })

        for r in (
            F(0),
            F(1, 100),
            F(1, 20)
        ):

            for alpha in alphas:

                prob, q = joint_noise(
                    p,
                    alpha
                )

                key = (
                    f"p={p};alpha={alpha};extra={r}"
                )

                group = defaultdict(list)

                individual = []

                for i, (
                    family,
                    name,
                    m,
                    pulses,
                    metric
                ) in enumerate(cases):

                    raw = base[i, p]

                    if q == p and r == 0:

                        check_rho, check_den = (
                            encoded_density(
                                m,
                                pulses,
                                q,
                                r
                            )
                        )

                        enc = density_success(
                            check_rho,
                            check_den,
                            metric,
                            m
                        )

                        assert enc == raw

                    else:

                        rho, den = encoded_density(
                            m,
                            pulses,
                            q,
                            r
                        )

                        enc = density_success(
                            rho,
                            den,
                            metric,
                            m
                        )

                    assert 0 <= raw <= 1
                    assert 0 <= enc <= 1

                    if alpha == 1 and r == 0:
                        assert enc == 1

                    R = counts[i]

                    scores = {}

                    for w in WEIGHTS:

                        scores[str(w)] = efficiency(
                            raw,
                            enc,
                            cost(R, "raw", w),
                            cost(R, "encoded", w)
                        )

                    if alpha == F(1, 2) and r == 0:

                        assert all(
                            v["resource_preferred"] == "RAW"
                            for v in scores.values()
                        )

                    individual.append({

                        "algorithm": family,

                        "instance": name,

                        "raw_score": str(raw),

                        "encoded_score": str(enc),

                        "accuracy_gain": str(enc-raw),

                        "cost_weight_sensitivity": scores,
                    })

                    group[family].append(
                        (raw, enc, R)
                    )

                    evaluated += 1

                summaries = {}

                for family, rows in group.items():

                    raw_total = sum(
                        (a for a, _, _ in rows),
                        F(0)
                    )

                    enc_total = sum(
                        (b for _, b, _ in rows),
                        F(0)
                    )

                    decisions = {}

                    for w in WEIGHTS:

                        raw_cost = sum(
                            cost(R, "raw", w)
                            for _, _, R in rows
                        )

                        enc_cost = sum(
                            cost(R, "encoded", w)
                            for _, _, R in rows
                        )

                        decisions[str(w)] = {

                            "raw_total_trial_cost":
                                raw_cost,

                            "encoded_total_trial_cost":
                                enc_cost,

                            **efficiency(
                                raw_total,
                                enc_total,
                                raw_cost,
                                enc_cost
                            ),
                        }

                    summaries[family] = {

                        "instances": len(rows),

                        "raw_mean_score_exact":
                            str(raw_total/len(rows)),

                        "encoded_mean_score_exact":
                            str(enc_total/len(rows)),

                        "raw_mean_score_numeric":
                            float(raw_total/len(rows)),

                        "encoded_mean_score_numeric":
                            float(enc_total/len(rows)),

                        "group_cost_weight_sensitivity":
                            decisions,
                    }

                    if (
                        decisions["1"]["resource_preferred"]
                        == "ENCODED"
                    ):

                        k = (p, r, family)

                        critical_grid[k] = min(
                            alpha,
                            critical_grid.get(k, alpha)
                        )

                grid[key] = {

                    "physical_marginal_p":
                        str(p),

                    "shared_flip_fraction_alpha":
                        str(alpha),

                    "joint_probabilities_00_10_01_11":
                        [str(x) for x in prob],

                    "encoded_logical_phase_flip_probability":
                        str(q),

                    "extra_control_error_per_additional_term":
                        str(r),

                    "summary": summaries,

                    "individual": individual,
                }

    # Noiseless resource control:
    # equal accuracy, greater encoded cost.

    for i, R in enumerate(counts):

        assert base[i, F(0)] == 1

        assert (
            cost(R, "encoded", 1)
            > cost(R, "raw", 1)
        )

    # Independent noise control.

    prob, q = joint_noise(
        F(1, 10),
        F(1, 10)
    )

    assert q == F(9, 50)

    # Equal logical phase-error control.

    assert joint_noise(
        F(1, 10),
        F(1, 2)
    )[1] == F(1, 10)

    thresholds = {}

    for p in (
        F(1, 100),
        F(1, 10)
    ):

        for r in (
            F(0),
            F(1, 100),
            F(1, 20)
        ):

            for family in (
                "grover",
                "bernstein_vazirani",
                "deutsch_jozsa",
                "ghz"
            ):

                alpha = critical_grid.get(
                    (p, r, family)
                )

                thresholds[
                    f"p={p};extra={r};{family}"
                ] = (
                    str(alpha)
                    if alpha is not None
                    else None
                )

    report = {

        "checkpoint": "QN047",

        "status": "PASS",

        "algorithm_instances": len(cases),

        "grid_configurations": len(grid),

        "instance_configurations_evaluated":
            evaluated,

        "exact_rational_arithmetic": True,

        "correlation_parameter":
            "alpha = joint double-flip probability / marginal p",

        "resource_cost":
            "qubit slots + weight times modeled nonidentity Pauli term exposures",

        "weights_tested":
            list(WEIGHTS),

        "basis_preparation_and_measurement_assumed_ideal":
            True,

        "time_or_energy_calibration_claim": False,

        "hardware_advantage_claim": False,

        "fault_tolerance_claim": False,

        "resource_score_is_proxy_not_measured_runtime":
            True,

        "noiseless_resource_control":
            "RAW_PREFERRED",

        "first_encoded_preferred_sample_by_weight_1":
            thresholds,

        "instance_resources":
            counts,

        "grid":
            grid,
    }

    Path("verification.json").write_text(
        json.dumps(report, indent=2)+"\n"
    )

    for key, result in grid.items():

        if result[
            "shared_flip_fraction_alpha"
        ] in ("1/2", "3/4", "1"):

            print(key, {

                f: (
                    round(
                        s["raw_mean_score_numeric"], 8
                    ),
                    round(
                        s["encoded_mean_score_numeric"], 8
                    ),
                    s["group_cost_weight_sensitivity"][
                        "1"
                    ]["resource_preferred"]
                )

                for f, s in result["summary"].items()
            })

    print(
        "FIRST PREFERRED GRID SAMPLES:",
        json.dumps(thresholds, indent=2)
    )

    print(
        "\nPASS: QN047 — "
        "Exact correlation and resource break-even"
    )


if __name__ == "__main__":
    main()
