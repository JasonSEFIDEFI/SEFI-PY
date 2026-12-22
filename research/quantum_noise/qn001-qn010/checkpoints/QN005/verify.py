from fractions import Fraction as Q
from pathlib import Path
import json

def zeros(n):
    return [[Q(0) for j in range(n)] for i in range(n)]

# Classical random Z operation with an accessible
# classical record of the applied operation.
def classical_joint(rho):
    J = zeros(4)

    for s in range(2):
        for t in range(2):
            for e in range(2):
                J[2*s+e][2*t+e] = (
                    rho[s][t] * Q(1, 2) * (-1)**(e*(s+t))
                )

    return J

# Quantum interaction: CNOT from system to
# environment, initialized in |0>.
def quantum_joint(rho):
    J = zeros(4)

    for s in range(2):
        for t in range(2):
            J[3*s][3*t] = rho[s][t]

    return J

def trace_environment(J):
    return [
        [
            sum(J[2*s+e][2*t+e] for e in range(2))
            for t in range(2)
        ]
        for s in range(2)
    ]

def trace_system(J):
    return [
        [
            sum(J[2*s+e][2*s+f] for s in range(2))
            for f in range(2)
        ]
        for e in range(2)
    ]

def quantum_eraser(J):
    R = zeros(2)

    for sign in (1, -1):
        for s in range(2):
            for t in range(2):
                conditional = sum(
                    Q(1, 2) * sign**(e+f)
                    * J[2*s+e][2*t+f]
                    for e in range(2)
                    for f in range(2)
                )

                R[s][t] += sign**(s+t) * conditional

    return R

# Verify equality of the two reduced channels
# on a complete operator basis.
for s in range(2):
    for t in range(2):
        E = zeros(2)
        E[s][t] = Q(1)

        C = classical_joint(E)
        J = quantum_joint(E)

        expected = E if s == t else zeros(2)

        assert trace_environment(C) == expected
        assert trace_environment(J) == expected

        # Access to the quantum environment allows
        # perfect recovery via measurement and correction.
        assert quantum_eraser(J) == E

# Examine the |+> input.
plus = [[Q(1, 2), Q(1, 2)],
        [Q(1, 2), Q(1, 2)]]

C = classical_joint(plus)
J = quantum_joint(plus)

assert C != J
assert trace_environment(C) == trace_environment(J)
assert trace_system(C) == trace_system(J)

# X tensor X distinguishes the joint states.
xx_classical = sum(C[i][3-i] for i in range(4))
xx_quantum = sum(J[i][3-i] for i in range(4))

assert xx_classical == 0
assert xx_quantum == 1

# Exact partial-transpose entanglement certificate.
PT = [
    [
        J[2*s+f][2*t+e]
        for t in range(2)
        for f in range(2)
    ]
    for s in range(2)
    for e in range(2)
]

v = [0, 1, -1, 0]

assert [
    sum(PT[i][j] * v[j] for j in range(4))
    for i in range(4)
] == [Q(-1, 2)*x for x in v]

assert quantum_eraser(J) == plus

result = {
    "checkpoint": "QN005",
    "status": "PASS",
    "identical_reduced_channels": True,
    "operator_basis_verified": True,
    "identical_marginals_for_plus_input": True,
    "distinct_joint_states": True,
    "classical_XX_expectation": str(xx_classical),
    "quantum_XX_expectation": str(xx_quantum),
    "quantum_partial_transpose_eigenvalue": "-1/2",
    "environment_assisted_perfect_recovery": True
}

Path("verification.json").write_text(
    json.dumps(result, indent=2) + "\n"
)

print(json.dumps(result, indent=2))
print("\nPASS: QN005 — Physical-origin inequivalence")
