# CP098: Exact Restricted-Family Dirac Preservation Obstruction

Date: 2026-11-28

## Scope

This checkpoint concerns the candidate canonical Hamiltonian
construction investigated in CP098.

The result is restricted to the explicitly constructed
real algebraic witness and the canonical definitions
inherited from R27U.

It does not establish unrestricted inconsistency,
physical validity, or any claim concerning consciousness.

## Definitions

Let

    D = {B,H}
    K1 = {D,phi1}
    K2 = {D,phi2}
    J = {D,H}

For the candidate total Hamiltonian

    H_T = H + lambda1*phi1 + lambda2*phi2

preservation of D on the primary constraint surface
requires

    J + lambda1*K1 + lambda2*K2 = 0.

The multipliers are assumed finite and regular.

## Exact witness

Define

    x = w^2 = 1
    y = rho^2 = 5
    t = z^2

where t is the larger positive root of

    18322656640*t^2
    - 3540779105575*t
    + 140523219354001 = 0.

Choose

    w = 1
    rho = sqrt(5)
    z = sqrt(t)

and

    b = -11854249*sqrt(5)/(297910*sqrt(t)).

The complete canonical phase-space substitution is
specified in R29BO and reconstructed in R29BR,
R29BS, and R29BT.

## Verified canonical conditions

The following nine selected expressions vanish exactly:

    phi1 = 0
    phi2 = 0
    chi = 0
    psi = 0
    theta = 0
    A = 0
    B = 0
    Q = 0
    H = 0

Additionally,

    D = 0
    K1 = 0
    K2 = 0.

The vanishing of Q at the witness does not establish
that Q preservation is a necessary dynamical condition.

## Exact preservation obstruction

R29BS and R29BT independently reconstruct J using
different symbolic differentiation procedures.

Their exact difference is zero.

The numerical diagnostic is

    J = -2036.93163960487582459091809496...

Nonvanishing is certified by the following polynomial,
reported by SymPy as the minimal polynomial of J:

    80053246576197121056554896977181564000*s^4
    - 1662727923734467959941343593646378285464421075*s^2
    + 5520695841440472324869858305389511874821857179364324

Its constant coefficient is nonzero.

Consequently,

    J != 0.

Since K1 = K2 = 0, no finite regular choice of the two
primary multipliers can preserve D at this witness.

## Qualified conclusion

The selected instantaneous canonical conditions are
insufficient to guarantee preservation of D throughout
the investigated restricted family.

If D=0 is a mandatory preservation constraint, the
constructed witness must be excluded from the dynamically
admissible sector or the candidate dynamics must be revised.

This is a pointwise restricted-family obstruction,
not a proof that every point of the model is inconsistent.

## Verification sequence

- R29BO: canonical Jacobi reconstruction.
- R29BP: exact primary-bracket polynomial reduction.
- R29BQ: exact real degeneracy witness.
- R29BR: selected canonical witness conditions.
- R29BS: second Hamiltonian directional derivative.
- R29BT: independent canonical product-rule verification.

Both final verification methods share the canonical
definitions inherited from R27U.

## Outstanding obligations

- Establish provenance of the unrelated exported D symbol.
- Complete the canonical constraint inventory.
- Establish necessity of Q preservation.
- Classify the dynamically admissible degenerate sector.
- Establish unrestricted Dirac closure.
- Establish correspondence to the intended physical action.
- Perform independent physical validation.

No physical or consciousness claims are made.
