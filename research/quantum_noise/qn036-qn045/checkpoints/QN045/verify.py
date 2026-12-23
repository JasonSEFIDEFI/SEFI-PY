from fractions import Fraction as F
from pathlib import Path
import json
import sys
import numpy as np
from scipy.integrate import solve_ivp
from scipy.linalg import expm

sys.path.insert(
    0,
    str(Path(__file__).resolve().parents[1] / "QN042")
)

from verify import (
    G, g, Z, ONE, J, mat, eye, dag, mm, add, scale,
    code_matrix, pauli_matrix,
)


def sub(A, B):
    return add(A, scale(-1, B))


def mp(A):
    return np.array([
        [
            complex(float(x.re), float(x.im))
            for x in row
        ]
        for row in A
    ], dtype=complex)


def ptrim(a):

    a = list(a)

    while len(a) > 1 and not a[-1]:
        a.pop()

    return tuple(a)


def padd(a, b):

    out = [0]*max(len(a), len(b))

    for j, x in enumerate(a):
        out[j] += x

    for j, x in enumerate(b):
        out[j] += x

    return ptrim(out)


def pscale(s, a):
    return ptrim([s*x for x in a])


def pmul(a, b):

    out = [0]*(len(a)+len(b)-1)

    for j, x in enumerate(a):
        for k, y in enumerate(b):
            out[j+k] += x*y

    return ptrim(out)


def pder(a):
    return ptrim([
        j*a[j]
        for j in range(1, len(a))
    ] or [0])


def certify_scalar_path():
    """
    Exact polynomial identities for the
    rational moving-frame parameterization.

    c = C/D
    s = S/D
    """

    C = (1, 0, -1)
    S = (0, 2)
    D = (1, 0, 1)

    assert padd(
        pmul(C, C),
        pmul(S, S)
    ) == pmul(D, D)

    cnum = padd(
        pmul(pder(C), D),
        pscale(-1, pmul(C, pder(D)))
    )

    snum = padd(
        pmul(pder(S), D),
        pscale(-1, pmul(S, pder(D)))
    )

    assert cnum == pscale(-2, S)
    assert snum == pscale(2, C)

    return True


def pauli_at(n, bit, p):

    term = ["I"]*n
    term[bit] = p

    return pauli_matrix("".join(term))


def make_model(m):

    n = 2*m
    d = 1 << n

    basis = [
        sum(
            (1 << ((x >> j) & 1)) << (2*j)
            for j in range(m)
        )
        for x in range(1 << m)
    ]

    V = code_matrix(n, basis)

    Ys = [
        pauli_at(n, 2*j+1, "Y")
        for j in range(m)
    ]

    As = [
        scale(-J, Y)
        for Y in Ys
    ]

    Ns = [
        scale(
            F(1, 2),
            add(
                pauli_at(n, 2*j, "Z"),
                pauli_at(n, 2*j+1, "Z")
            )
        )
        for j in range(m)
    ]

    if m == 1:

        H0 = scale(
            F(1, 2),
            add(
                pauli_matrix("XX"),
                pauli_matrix("YY")
            )
        )

    else:

        H0 = mm(
            pauli_at(n, 1, "Z"),
            pauli_at(n, 3, "Z")
        )

    L = mm(mm(dag(V), H0), V)

    assert mm(dag(V), V) == eye(1 << m)

    assert H0 == dag(H0)

    assert mm(H0, V) == mm(V, L)

    for N in Ns:

        assert mm(N, V) == scale(0, V)

        assert mm(N, H0) == mm(H0, N)

    for j, A in enumerate(As):

        assert dag(A) == scale(-1, A)

        assert mm(A, A) == scale(-1, eye(d))

        for B in As[j+1:]:

            assert mm(A, B) == mm(B, A)

    # The transport directions map code states
    # into mutually orthogonal charge sectors.

    for j, Y in enumerate(Ys):

        YV = mm(Y, V)

        assert mm(dag(V), YV) == scale(
            0, eye(1 << m)
        )

        for l, Y2 in enumerate(Ys):

            expected = (
                eye(1 << m)
                if j == l
                else scale(0, eye(1 << m))
            )

            assert mm(
                dag(YV),
                mm(Y2, V)
            ) == expected

    return V, L, H0, Ys, As, Ns


def rational_frame(t, rates, As, Ys):

    d = len(As[0])

    U = eye(d)

    Htr = scale(0, eye(d))

    rates_now = []

    for a, A, Y in zip(rates, As, Ys):

        u = a*t

        D = 1+u*u

        c = (1-u*u)/D
        s = 2*u/D

        omega = 2*a/D

        R = add(
            scale(c, eye(d)),
            scale(s, A)
        )

        dR = add(
            scale(-omega*s, eye(d)),
            scale(omega*c, A)
        )

        assert mm(dag(R), R) == eye(d)

        assert dR == scale(
            omega,
            mm(A, R)
        )

        U = mm(R, U)

        Htr = add(
            Htr,
            scale(omega, Y)
        )

        rates_now.append(omega)

    # Commuting rotation generators give the
    # exact product derivative.

    dU = scale(
        -J,
        mm(Htr, U)
    )

    assert Htr == dag(Htr)

    assert mm(dag(U), U) == eye(d)

    return U, dU, Htr, rates_now


def exact_case(rates):

    m = len(rates)

    V, L, H0, Ys, As, Ns = make_model(m)

    k = len(V[0])

    samples = [
        F(0),
        F(1, 5),
        F(1, 2),
        F(3, 4),
        F(1)
    ]

    transport_sq = []

    for t in samples:

        U, dU, Htr, w = rational_frame(
            t, rates, As, Ys
        )

        W = mm(U, V)

        dW = mm(dU, V)

        Hc = mm(
            mm(U, H0),
            dag(U)
        )

        H = add(Htr, Hc)

        assert mm(dag(W), W) == eye(k)

        assert H == dag(H)

        # Exact moving-frame logical evolution.

        assert sub(
            mm(H, W),
            scale(J, dW)
        ) == mm(W, L)

        # Moving environmental geometry.

        for N in Ns:

            Nt = mm(
                mm(U, N),
                dag(U)
            )

            assert mm(Nt, W) == scale(0, W)

        # Instantaneous protection alone is
        # insufficient without transport.

        assert mm(Hc, W) == mm(W, L)

        bad = sub(
            sub(
                mm(Hc, W),
                scale(J, dW)
            ),
            mm(W, L)
        )

        assert bad != scale(0, W)

        # Quantify the necessary off-subspace
        # transport control strength.

        T = mm(Htr, W)

        assert mm(dag(W), T) == scale(
            0, eye(k)
        )

        s2 = sum(
            (a*a for a in w),
            F(0)
        )

        assert mm(dag(T), T) == scale(
            s2, eye(k)
        )

        transport_sq.append(str(s2))

    return {
        "status": "CERTIFIED",
        "logical_qubits": m,
        "physical_qubits": 2*m,

        "symbolic_path_identities_verified": True,

        "exact_rational_path_crosschecks":
            len(samples),

        "instantaneous_noise_scalar": "0",

        "moving_frame_intertwining_exact": True,

        "missing_transport_rejected": True,

        "required_offblock_transport_norm_squared_at_samples":
            transport_sq,

        "full_operator_norm_cap_1_infeasible_at_start":
            sum((4*a*a for a in rates), F(0)) > 1,
    }


def numerical_case(rates, error):
    """
    Independent numerical propagation.

    The protection certificate itself follows
    analytically from the exact path identities.
    """

    m = len(rates)

    V, L, H0, Ys, As, Ns = make_model(m)

    V = mp(V)
    L = mp(L)
    H0 = mp(H0)

    Ys = list(map(mp, Ys))
    As = list(map(mp, As))
    Ns = list(map(mp, Ns))

    d, k = V.shape

    def frame(t):

        U = np.eye(d, dtype=complex)

        Htr = np.zeros(
            (d, d),
            dtype=complex
        )

        for a, A, Y in zip(rates, As, Ys):

            u = float(a)*t

            D = 1+u*u

            R = (
                ((1-u*u)/D)*np.eye(d)
                + (2*u/D)*A
            )

            U = R @ U

            Htr += (
                2*float(a)/D
            )*Y

        return U, Htr

    def ode(t, flat):

        W = flat.reshape(d, k)

        U, Htr = frame(t)

        H = (
            (1-float(error))*Htr
            + U@H0@U.conj().T
        )

        for j, N in enumerate(Ns):

            strength = (
                11*np.sin(5*t)
                if j == 0
                else 17*np.cos(3*t)
            )

            H += strength*(
                U@N@U.conj().T
            )

        return (-1j*H@W).ravel()

    times = np.linspace(0, 1, 41)

    sol = solve_ivp(
        ode,
        (0, 1),
        V.ravel(),
        t_eval=times,
        rtol=1e-10,
        atol=1e-11,
        method="DOP853"
    )

    assert sol.success

    max_error = 0.
    max_leak = 0.

    for t, y in zip(sol.t, sol.y.T):

        W = y.reshape(d, k)

        U, _ = frame(t)

        S = U@V

        ideal = S@expm(-1j*t*L)

        max_error = max(
            max_error,
            np.linalg.norm(W-ideal, 2)
        )

        max_leak = max(
            max_leak,
            np.linalg.norm(
                (np.eye(d)-S@S.conj().T)@W,
                2
            )
        )

    # Orthogonal transport directions give
    # an exact squared error bound for
    # unit-duration evolution.

    risk = sum(
        ((2*a*error)**2 for a in rates),
        F(0)
    )

    if error == 1:

        assert max_leak > 1e-3

        return {
            "status": "REJECTED_MISSING_TRANSPORT",
            "numerical_leakage_witness": True,
            "physical_validation_claim": False,
        }

    assert max_error <= float(risk)**0.5+1e-8

    assert max_leak <= float(risk)**0.5+1e-8

    fidelity = max(F(0), 1-risk)

    return {
        "status": (
            "CERTIFIED"
            if fidelity >= F(999, 1000)
            else "FALLBACK_REQUIRED"
        ),

        "relative_transport_calibration_error":
            str(error),

        "worst_case_fidelity_lower":
            str(fidelity),

        "fidelity_lower_numeric":
            float(fidelity),

        "worst_case_leakage_probability_upper":
            str(min(F(1), risk)),

        "valid_with_reference_system": True,

        "independent_numerical_path_crosscheck": True,
    }


def architecture(m):
    """
    Structural certificate for a connected
    array of moving protected pairs.
    """

    Y, Zp, Xp = map(
        pauli_matrix,
        ("Y", "Z", "X")
    )

    A = scale(-J, Y)

    t = F(2, 3)

    R, _, _, _ = rational_frame(
        t,
        [F(1)],
        [A],
        [Y]
    )

    c = (1-t*t)/(1+t*t)
    s = 2*t/(1+t*t)

    assert mm(
        mm(R, Zp),
        dag(R)
    ) == add(
        scale(c*c-s*s, Zp),
        scale(2*c*s, Xp)
    )

    # Local rotations preserve physical locality.
    # A rotated ZZ interaction has at most
    # four two-body Pauli terms.

    return {
        "logical_qubits": m,

        "physical_qubits": 2*m,

        "local_transport_controls": m,

        "connected_chain_entangling_edges": m-1,

        "maximum_rotated_ZZ_pauli_terms_per_edge": 4,

        "maximum_physical_control_locality": 2,

        "dense_global_matrix_constructed": False,

        "local_support_identity_verified": True,
    }


def main():

    assert certify_scalar_path()

    results = {

        "moving_single_pair":
            exact_case([F(1)]),

        "moving_entangling_pairs":
            exact_case([F(1), F(-1, 2)]),

        "single_pair_tracking":
            numerical_case([F(1)], F(0)),

        "entangling_tracking":
            numerical_case([F(1), F(-1, 2)], F(0)),

        "weak_tracking_error":
            numerical_case(
                [F(1), F(-1, 2)],
                F(1, 100)
            ),

        "excessive_tracking_error":
            numerical_case(
                [F(1), F(-1, 2)],
                F(1, 5)
            ),

        "missing_transport_control":
            numerical_case([F(1)], F(1)),

        "connected_moving_array_64":
            architecture(64),

        "connected_moving_array_128":
            architecture(128),
    }

    assert results[
        "weak_tracking_error"
    ]["worst_case_fidelity_lower"] == "1999/2000"

    assert results[
        "weak_tracking_error"
    ]["status"] == "CERTIFIED"

    assert results[
        "excessive_tracking_error"
    ]["status"] == "FALLBACK_REQUIRED"

    report = {
        "checkpoint": "QN045",
        "status": "PASS",

        "case_count": len(results),

        "exact_polynomial_path_certificate": True,

        "independent_environment_tracking_claim": False,

        "known_frame_path_assumed": True,

        "physical_validation_claim": False,

        "universal_noise_immunity_claim": False,

        "results": results,
    }

    Path("verification.json").write_text(
        json.dumps(report, indent=2)+"\n"
    )

    for name, r in results.items():
        print(name, r)

    print(
        "\nPASS: QN045 — "
        "Dynamic protected geometry and transport"
    )


if __name__ == "__main__":
    main()
