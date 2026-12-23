from collections import defaultdict, Counter
from fractions import Fraction as F
from pathlib import Path
import json


def primitive_compile(circuit):

    out = []

    for op, a, *tail in circuit:

        if op == "CNOT":

            b = tail[0]

            out.extend([
                ("H", b),
                ("CZ", a, b),
                ("H", b)
            ])

        else:
            out.append((op, a, *tail))

    return out


def logical_action(gate, x):

    op, a, *tail = gate

    v = (x >> a) & 1

    if op == "H":
        return [
            (x, (-1)**v),
            (x ^ (1 << a), 1)
        ]

    if op == "X":
        return [(x ^ (1 << a), 1)]

    if op == "Z":
        return [(x, (-1)**v)]

    if op == "CZ":
        return [
            (x, (-1)**(v*((x >> tail[0]) & 1)))
        ]

    if op == "CNOT":
        return [
            (x ^ (1 << tail[0]) if v else x, 1)
        ]

    raise ValueError(gate)


def encoded_action(gate, x):
    """
    Physical basis actions within the
    certified pair-code geometry.
    """

    op, a, *tail = gate

    low = 2*a
    high = 2*a+1

    assert ((x >> low) & 3).bit_count() == 1

    v = (x >> high) & 1

    exchange = (
        (1 << low)
        | (1 << high)
    )

    # Protected H from exchange and Z generators.
    # Track sqrt(2) normalization separately.

    if op == "H":
        return [
            (x, (-1)**v),
            (x ^ exchange, 1)
        ]

    if op == "X":
        return [(x ^ exchange, 1)]

    if op == "Z":
        return [(x, (-1)**v)]

    if op == "CZ":

        b = tail[0]

        return [
            (
                x,
                (-1)**(
                    v*((x >> (2*b+1)) & 1)
                )
            )
        ]

    raise ValueError(gate)


def state_step(psi, gate, action):

    out = defaultdict(int)

    for x, a in psi.items():

        for y, b in action(gate, x):

            out[y] += a*b

    return {
        x: a
        for x, a in out.items()
        if a
    }


def ideal_state(circuit):

    psi = {0: 1}
    den = 1

    for gate in circuit:

        psi = state_step(
            psi,
            gate,
            logical_action
        )

        if gate[0] == "H":
            den *= 2

        assert sum(
            a*a for a in psi.values()
        ) == den

    return psi, den


def embedded_to_logical(m, x):

    y = 0

    for j in range(m):

        pair = (x >> (2*j)) & 3

        assert pair in (1, 2)

        y |= ((pair >> 1) & 1) << j

    return y


def encoded_state(m, pulses):
    """
    Sparse physical-index simulation.

    No recovery.
    No postselection.
    No projection.
    """

    initial = sum(
        1 << (2*j)
        for j in range(m)
    )

    psi = {initial: 1}
    den = 1

    checks = 0
    max_support = 1

    for gate in pulses:

        psi = state_step(
            psi,
            gate,
            encoded_action
        )

        if gate[0] == "H":
            den *= 2

        assert sum(
            a*a for a in psi.values()
        ) == den

        # Each common pair phase flip acts as
        # a scalar on the entire protected code.
        #
        # Every populated basis state must
        # remain in its protected charge sector.

        for x in psi:

            for j in range(m):

                assert (
                    ((x >> (2*j)) & 3).bit_count()
                    == 1
                )

                checks += 1

        max_support = max(
            max_support,
            len(psi)
        )

    logical = {
        embedded_to_logical(m, x): a
        for x, a in psi.items()
    }

    assert len(logical) == len(psi)

    return logical, den, checks, max_support


def density_step(rho, gate):

    out = defaultdict(int)

    for (x, y), value in rho.items():

        for a, sign_a in logical_action(gate, x):

            for b, sign_b in logical_action(gate, y):

                out[a, b] += (
                    value*sign_a*sign_b
                )

    return {
        xy: val
        for xy, val in out.items()
        if val
    }


def raw_density(m, pulses, p):
    """
    Exact unencoded channel simulation.

    Use the same abstract primitive gate slots
    as the encoded calculation.
    """

    rho = {(0, 0): 1}

    den = 1

    dephase = 1-2*p

    numerator = dephase.numerator
    denominator = dephase.denominator

    factors = [
        numerator**h
        * denominator**(m-h)
        for h in range(m+1)
    ]

    for gate in pulses:

        rho = density_step(rho, gate)

        if gate[0] == "H":
            den *= 2

        # Each raw qubit experiences the same
        # marginal phase flip as one member
        # of the corresponding encoded pair.

        rho = {
            (x, y):
                val*factors[(x ^ y).bit_count()]
            for (x, y), val in rho.items()
            if val*factors[(x ^ y).bit_count()]
        }

        den *= denominator**m

        assert sum(
            v
            for (x, y), v in rho.items()
            if x == y
        ) == den

    return rho, den


def state_success(psi, den, metric, m):

    kind, value = metric

    if kind == "target":

        mask, target = value

        return F(
            sum(
                a*a
                for x, a in psi.items()
                if x & mask == target
            ),
            den
        )

    if kind == "nonzero":

        return F(
            sum(
                a*a
                for x, a in psi.items()
                if x & value
            ),
            den
        )

    if kind == "ghz":

        last = (1 << m)-1

        return F(
            (
                psi.get(0, 0)
                + psi.get(last, 0)
            )**2,
            2*den
        )

    raise ValueError(metric)


def density_success(rho, den, metric, m):

    kind, value = metric

    if kind == "target":

        mask, target = value

        return F(
            sum(
                v
                for (x, y), v in rho.items()
                if x == y and x & mask == target
            ),
            den
        )

    if kind == "nonzero":

        return F(
            sum(
                v
                for (x, y), v in rho.items()
                if x == y and x & value
            ),
            den
        )

    if kind == "ghz":

        last = (1 << m)-1

        return F(
            sum(
                rho.get((x, y), 0)
                for x in (0, last)
                for y in (0, last)
            ),
            2*den
        )

    raise ValueError(metric)


def benchmark(
    name,
    m,
    circuit,
    metric,
    p=F(1, 10)
):

    pulses = primitive_compile(circuit)

    ideal, iden = ideal_state(circuit)

    physical, pden, checks, support = encoded_state(
        m,
        pulses
    )

    overlap = sum(
        a*physical.get(x, 0)
        for x, a in ideal.items()
    )

    assert F(
        overlap*overlap,
        iden*pden
    ) == 1

    protected = state_success(
        physical,
        pden,
        metric,
        m
    )

    assert protected == 1

    clean, cden = raw_density(
        m,
        pulses,
        F(0)
    )

    assert density_success(
        clean,
        cden,
        metric,
        m
    ) == 1

    raw, rden = raw_density(
        m,
        pulses,
        p
    )

    raw_score = density_success(
        raw,
        rden,
        metric,
        m
    )

    assert 0 <= raw_score <= 1

    # Count abstract control pulses and
    # nonidentity Pauli term activations.
    #
    # These are not hardware time estimates.

    term_weight = {
        "H": 3,
        "X": 2,
        "Z": 1,
        "CZ": 3
    }

    counts = Counter(
        gate[0]
        for gate in pulses
    )

    activations = sum(
        term_weight[op]*count
        for op, count in counts.items()
    )

    return {

        "name": name,

        "logical_qubits": m,

        "raw_physical_qubits": m,

        "encoded_physical_qubits": 2*m,

        "additional_ideal_basis_preparation_flips": m,

        "high_level_gate_count": len(circuit),

        "matched_primitive_gate_slots": len(pulses),

        "primitive_gate_counts": dict(counts),

        "encoded_nonidentity_Pauli_term_activations":
            activations,

        "metric": (
            "GHZ_state_fidelity"
            if metric[0] == "ghz"
            else "algorithm_success"
        ),

        "raw_phase_flip_probability_per_qubit_per_slot":
            str(p),

        "encoded_common_pair_phase_flip_probability_per_pair_per_slot":
            str(p),

        "raw_noisy_score_exact":
            str(raw_score),

        "encoded_noisy_score_exact":
            str(protected),

        "raw_noisy_score_numeric":
            float(raw_score),

        "encoded_noisy_score_numeric":
            float(protected),

        "absolute_gain_exact":
            str(protected-raw_score),

        "exact_ideal_state_crosscheck": True,

        "physical_charge_checks": checks,

        "maximum_populated_physical_basis_states":
            support,

        "recovery_operations": 0,
    }


def bv(n, secret):

    anc = n

    circuit = (
        [("X", anc)]
        + [("H", j) for j in range(n+1)]
    )

    circuit += [
        ("CNOT", j, anc)
        for j in range(n)
        if (secret >> j) & 1
    ]

    circuit += [
        ("H", j)
        for j in range(n)
    ]

    return circuit, (
        "target",
        ((1 << n)-1, secret)
    )


def dj(n, secret, offset):

    circuit, _ = bv(n, secret)

    if offset:

        circuit.insert(
            len(circuit)-n,
            ("X", n)
        )

    mask = (1 << n)-1

    metric = (
        ("target", (mask, 0))
        if secret == 0
        else ("nonzero", mask)
    )

    return circuit, metric


def grover(target):

    h = [
        ("H", 0),
        ("H", 1)
    ]

    x = [
        ("X", 0),
        ("X", 1)
    ]

    mark = [
        ("X", j)
        for j in (0, 1)
        if not (target >> j) & 1
    ]

    circuit = (
        h
        + mark
        + [("CZ", 0, 1)]
        + mark
    )

    circuit += (
        h
        + x
        + [("CZ", 0, 1)]
        + x
        + h
    )

    return circuit, (
        "target",
        (3, target)
    )


def ghz(n):

    circuit = [
        ("H", 0)
    ] + [
        ("CNOT", j, j+1)
        for j in range(n-1)
    ]

    return circuit, ("ghz", None)


def main():

    groups = {
        "grover": [],
        "bernstein_vazirani": [],
        "deutsch_jozsa": [],
        "ghz": [],
    }

    # Grover: every two-qubit target.

    for target in range(4):

        circuit, metric = grover(target)

        groups["grover"].append(
            benchmark(
                f"target_{target}",
                2,
                circuit,
                metric
            )
        )

    # Bernstein-Vazirani: all three-bit secrets.

    for secret in range(8):

        circuit, metric = bv(3, secret)

        groups["bernstein_vazirani"].append(
            benchmark(
                f"secret_{secret}",
                4,
                circuit,
                metric
            )
        )

    # Deutsch-Jozsa: all two-input affine functions.

    for secret in range(4):

        for offset in (0, 1):

            circuit, metric = dj(
                2,
                secret,
                offset
            )

            groups["deutsch_jozsa"].append(
                benchmark(
                    f"affine_{secret}_{offset}",
                    3,
                    circuit,
                    metric
                )
            )

    # Entanglement preparation at increasing size.

    for n in (2, 3, 5):

        circuit, metric = ghz(n)

        groups["ghz"].append(
            benchmark(
                f"ghz_{n}",
                n,
                circuit,
                metric
            )
        )

    # Negative control:
    # imperfectly correlated phase disturbance.
    #
    # A single-member phase flip acts as
    # logical Z rather than a harmless scalar.

    circuit, metric = ghz(3)

    psi, den, _, _ = encoded_state(
        3,
        primitive_compile(circuit)
    )

    flipped = {
        x: a*(-1)**(x & 1)
        for x, a in psi.items()
    }

    p = F(1, 10)

    bad = (
        (1-p)*state_success(
            psi, den, metric, 3
        )
        + p*state_success(
            flipped, den, metric, 3
        )
    )

    assert bad == F(9, 10)

    summaries = {}

    for name, cases in groups.items():

        n = len(cases)

        raw = sum(
            (
                F(c["raw_noisy_score_exact"])
                for c in cases
            ),
            F(0)
        )/n

        encoded = sum(
            (
                F(c["encoded_noisy_score_exact"])
                for c in cases
            ),
            F(0)
        )/n

        summaries[name] = {
            "instances": n,

            "mean_raw_score_exact":
                str(raw),

            "mean_raw_score_numeric":
                float(raw),

            "mean_protected_score_exact":
                str(encoded),

            "mean_protected_score_numeric":
                float(encoded),

            "mean_absolute_gain_numeric":
                float(encoded-raw),
        }

        print(name, summaries[name])

    report = {

        "checkpoint": "QN046",

        "status": "PASS",

        "algorithm_instance_count":
            sum(map(len, groups.values())),

        "exact_integer_rational_arithmetic": True,

        "protected_phase_noise_model":
            "common Pauli Z on both members of each pair",

        "raw_comparison_model":
            "one member per pair with the same marginal phase flips",

        "noise_clock":
            "each matched abstract primitive slot",

        "ideal_basis_preparation_assumed": True,

        "ideal_logical_measurement_assumed": True,

        "physical_runtime_advantage_claim": False,

        "arbitrary_noise_immunity_claim": False,

        "fault_tolerance_claim": False,

        "physical_validation_claim": False,

        "summaries": summaries,

        "instances": groups,

        "single_member_phase_error_control": {
            "status": "NOT_PROTECTED",

            "phase_flip_probability":
                str(p),

            "GHZ_fidelity_exact":
                str(bad),
        },
    }

    Path("verification.json").write_text(
        json.dumps(report, indent=2)+"\n"
    )

    print(
        "single_member_phase_error_control",
        report["single_member_phase_error_control"]
    )

    print(
        "\nPASS: QN046 — "
        "Exact geometry-native quantum algorithm benchmarks"
    )


if __name__ == "__main__":
    main()
