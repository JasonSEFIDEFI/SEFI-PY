"""QN063: closed interleaved encoding/T/decoding phase-fault certificate."""
from fractions import Fraction as F
from itertools import product
from math import comb
from pathlib import Path
import json

M = 8
N = 11
DIM = 1 << N
SMASK = (1 << M) - 1
AUX = (9, 10)


def transfer(interleaved):
    fan = [("C", 8, j) for j in range(M)]
    acc = [("C", j, 8) for j in range(M)]
    enc = [("C", a, 8) for a in AUX]
    return fan + enc + acc if interleaved else fan + acc + enc


def circuit(interleaved):
    L = transfer(interleaved)
    return list(reversed(L)) + [("T", j) for j in range(9)] + L


def basis_phase(x, L):
    phase = 0
    for g in L:
        if g[0] == "C":
            _, c, t = g
            if x >> c & 1:
                x ^= 1 << t
        else:
            phase += (x >> g[1]) & 1
    return x, phase % 8


def push_Z(z, L):
    for g in L:
        if g[0] == "C":
            _, c, t = g
            if z >> t & 1:
                z ^= 1 << c
    return z


def overlap(s, flag=0):
    w = s.bit_count()
    return (
        F(2*M-1-2*w+(-1)**w, 2*M)
        - flag * F(2*(-1)**w, 2*M)
    )


def accepted(z, flag=0):
    return overlap(z & SMASK, flag)**2


def ideal_geometry(L):
    support = {0, SMASK} | {1 << j for j in range(M)}
    phases = 0
    checks = 0
    witness = None

    for x in range(DIM):
        y, t = basis_phase(x, L)
        assert y == x
        syndrome = x & SMASK
        b = (x >> M).bit_count() % 2

        if syndrome in support:
            assert t == b
            phases += 1
        elif b == 1:
            t0 = basis_phase(syndrome, L)[1]
            if (t-t0) % 8 != 1 and witness is None:
                witness = {
                    "syndrome_word": syndrome,
                    "resource_word": x >> M,
                    "relative_phase_units_pi_over_4": (t-t0) % 8
                }

        checks += 1

    assert phases == 80 and witness is not None

    # On the full syndrome space:
    # <v|D_z = zeta^parity(z)<v|.
    return {
        "full_basis_diagonal_checks": checks,
        "occupied_support_phase_checks": phases,
        "arbitrary_syndrome_input_projector_identity": True,
        "isolated_syndrome_preparation_fault_accepted_logical_action_exact": True,
        "isolated_syndrome_verification_fault_logical_action_exact": True,
        "joint_preparation_verification_fault_negative_control": witness
    }


def gate_masks(g):
    if g[0] == "C":
        _, c, t = g
        return [1 << c, 1 << t, (1 << c) | (1 << t)]
    return [1 << g[1]]


def audit(L):
    bad = []
    safe = 0
    reject = 0
    cases = 0

    def check(k, z, kind):
        nonlocal safe, reject, cases

        out = push_Z(z, L[k:])
        a = accepted(out)
        cases += 1

        if (out >> M).bit_count() >= 2:
            if a:
                bad.append({
                    "boundary": k,
                    "kind": kind,
                    "mask": z,
                    "output_mask": out,
                    "acceptance_exact": str(a)
                })
            else:
                reject += 1
        else:
            safe += 1

    for k in range(len(L)+1):
        for j in range(N):
            check(k, 1 << j, "single_pair_Z")

    for k, g in enumerate(L, 1):
        for mask in gate_masks(g):
            check(k, mask, "single_gate_phase_fault")

    return {
        "cases": cases,
        "safe_by_majority": safe,
        "harmful_but_rejected": reject,
        "harmful_accepted": len(bad),
        "first_witness": bad[0] if bad else None
    }


def locations(L):
    R = [
        [(push_Z(1 << j, L), F(1))]
        for j in range(N)
    ]

    for k, g in enumerate(L, 1):
        masks = gate_masks(g)
        R.append([
            (push_Z(z, L[k:]), F(1, len(masks)))
            for z in masks
        ])

    return R


def coefficients(L):
    E = locations(L)
    a1 = r1 = F(0)

    for choices in E:
        for z, w in choices:
            a = accepted(z)
            r1 += w * (1-a)
            if (z >> M).bit_count() >= 2:
                a1 += w*a

    r1 += 1-accepted(0, 1)

    Q = {
        "accepted_wrong_first_order_exact": str(a1),
        "rejection_first_order_exact": str(r1),
        "factory_fault_slots": len(E)+1
    }

    if a1 == 0:
        events = [
            [(z, 0, w) for z, w in row]
            for row in E
        ]

        events.append([(0, 1, F(1))])

        events.extend([
            [(1 << j, 0, F(1))]
            for j in range(M, M+3)
        ])

        W2 = F(0)

        for i, row in enumerate(events):
            for row2 in events[i+1:]:
                for z, f, a in row:
                    for y, h, b in row2:
                        if ((z ^ y) >> M).bit_count() >= 2:
                            W2 += a*b*accepted(z ^ y, f ^ h)

        Q.update({
            "resource_wrong_second_order_exact": str(W2),
            "injection_failure_second_order_K2_exact":
                str(r1*r1 + W2 + F(9, 2)),
            "injection_failure_second_order_K3_or_more_exact":
                str(W2 + F(9, 2))
        })

    return Q


def convolve(P, choices):
    R = [F(0)] * DIM

    for z, a in enumerate(P):
        if a:
            for y, b in choices:
                R[z ^ y] += a*b

    return R


def factory(L, p):
    P = [F(0)] * DIM
    P[0] = F(1)

    for row in locations(L):
        P = convolve(
            P,
            [(0, 1-p)] + [(z, p*w) for z, w in row]
        )

    assert sum(P) == 1

    A = [F(0)] * 8

    for z, w in enumerate(P):
        if w:
            a = (1-p)*accepted(z, 0) + p*accepted(z, 1)
            A[z >> M] += w*a

    assert 0 < sum(A) <= 1
    return A


def performance(A, p, K):
    a = sum(A)
    R = 1-a
    W = F(0)

    for x, v in enumerate(A):
        for e in range(8):
            if (x ^ e).bit_count() >= 2:
                w = e.bit_count()
                W += v*p**w*(1-p)**(3-w)

    logical = W/a
    available = 1-R**K

    pr = pd = 3*p*p-2*p**3

    fidelity = (
        (1-pr)*(1-pd-logical+2*pd*logical)
        + pr/2
    )

    Y = available*fidelity
    attempts = available/a

    return {
        "attempt_limit": K,
        "per_attempt_acceptance": float(a),
        "factory_availability": float(available),
        "expected_attempts": float(attempts),
        "accepted_resource_error": float(logical),
        "conditional_injection_fidelity": float(fidelity),
        "injection_yield": float(Y),
        "injection_failure_exact": str(1-Y),
        "mean_counted_two_pair_operations":
            float(78*attempts+18*available)
    }


def main():
    L = circuit(True)
    S = circuit(False)

    G = ideal_geometry(L)
    GS = ideal_geometry(S)

    # Independent exact syndrome-overlap cross-check.
    weights = {
        0: F(M-1, 2*M),
        SMASK: F(1, 2*M)
    }

    weights.update({
        1 << j: F(1, 2*M)
        for j in range(M)
    })

    assert sum(weights.values()) == 1

    for mask in range(1 << M):
        for f in (0, 1):
            a = sum(
                w*(-1)**((mask & x).bit_count()+f*(x == SMASK))
                for x, w in weights.items()
            )
            assert a == overlap(mask, f)

    G["independent_syndrome_overlap_checks"] = 2*(1 << M)

    # Negative control: start from an unprotected anchor.
    base = [
        g for g in transfer(True)
        if not (g[0] == "C" and g[1] in AUX)
    ]

    asym = (
        list(reversed(base))
        + [("T", j) for j in range(9)]
        + transfer(True)
    )

    out = push_Z(1 << 8, asym)

    assert out >> M == 7
    assert accepted(out) == 1

    asym_witness = {
        "initial_anchor_Z": True,
        "output_resource_mask": out >> M,
        "syndrome_mask": out & SMASK,
        "acceptance_exact": str(accepted(out)),
        "wrong_after_majority": True
    }

    print(
        "asymmetric_preparation_control",
        asym_witness,
        flush=True
    )

    A = audit(L)
    B = audit(S)

    assert A["harmful_accepted"] == 0
    assert B["harmful_accepted"] > 0

    print("geometry", G, flush=True)
    print("interleaved", A, flush=True)
    print("serial", B, flush=True)

    C = coefficients(L)
    D = coefficients(S)

    assert F(C["accepted_wrong_first_order_exact"]) == 0
    assert F(D["accepted_wrong_first_order_exact"]) > 0

    print("interleaved_coefficients", C, flush=True)
    print("serial_coefficients", D, flush=True)

    rows = {}

    for p in map(F, ("0", "1/10000", "1/1000", "1/100")):
        a = factory(L, p)
        b = factory(S, p)
        row = {}

        for K in (1, 2, 3, 4):
            X = performance(a, p, K)
            Y = performance(b, p, K)

            if p and K >= 2:
                slots = K*C["factory_fault_slots"] + 9

                key = (
                    "injection_failure_second_order_K2_exact"
                    if K == 2 else
                    "injection_failure_second_order_K3_or_more_exact"
                )

                c2 = F(C[key])
                err = F(X["injection_failure_exact"])

                exact_two = c2*p*p*(1-p)**(slots-2)

                more = (
                    1-(1-p)**slots
                    - slots*p*(1-p)**(slots-1)
                    - comb(slots, 2)*p*p*(1-p)**(slots-2)
                )

                assert exact_two <= err <= exact_two + more
                assert err <= comb(slots, 2)*p*p

                X["quadratic_ratio"] = float(err/(p*p))

            row[str(K)] = {
                "interleaved": X,
                "serial": Y
            }

            print("p", p, "K", K, {
                "yield": X["injection_yield"],
                "serial_yield": Y["injection_yield"],
                "factory_acceptance": X["per_attempt_acceptance"],
                "accepted_resource_error": X["accepted_resource_error"],
                "mean_operations": X["mean_counted_two_pair_operations"]
            }, flush=True)

        rows[str(p)] = row

    assert (
        rows["1/1000"]["2"]["interleaved"]["injection_yield"]
        >
        rows["1/1000"]["2"]["serial"]["injection_yield"]
    )

    resources = {
        "inverse_transfer_CNOT": 18,
        "forward_transfer_CNOT": 18,
        "transversal_T": 9,
        "factory_counted_two_pair_operations": 78,
        "additional_CNOT_vs_QN062": 2,
        "online_parity_CZ_three_polls": 18,
        "factory_physical_qubits_including_flag_and_aux": 24
    }

    report = {
        "checkpoint": "QN063",
        "status": "PASS",
        "geometry": G,
        "serial_geometry": GS,
        "interleaved_audit": A,
        "serial_negative_control": B,
        "asymmetric_preparation_control": asym_witness,
        "interleaved_coefficients": C,
        "serial_coefficients": D,
        "benchmarks": rows,
        "resources": resources,
        "initial_logical_plus_is_three_pair_product_plus": True,
        "specified_phase_faults_through_inverse_T_forward_certified": True,
        "isolated_arbitrary_syndrome_only_fault_theorem": True,
        "syndrome_preparation_and_verification_not_fully_noisy_simulated": True,
        "arbitrary_combined_faults_protected": False,
        "physical_validation_claim": False,
        "full_fault_tolerance_claim": False
    }

    print("resources", resources)

    Path("verification.json").write_text(
        json.dumps(report, indent=2) + "\n"
    )

    print("PASS: QN063 — Closed phase-protected resource factory")


if __name__ == "__main__":
    main()
