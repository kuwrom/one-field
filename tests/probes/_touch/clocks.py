"""Field controls for clocks and resistance."""

from fractions import Fraction
from math import pi, sqrt

import numpy as np


def clock_reference(shift, vectors):
    """Control. The reading of the clock that changes

    Prepare two patches X,Y of the effective field. Keep Y at one eigenmode
    and shift X alone through that mode's three orientations. All component
    amounts and even XX† remain the same. With the contact term K(Y-X) in
    i dY/dt, the instantaneous rate into Y is -2K Im(Y†X). The two nontrivial
    placements have equal contact energy and opposite rates. Shift both
    patches together and the relative reading stays unchanged.

    These are separate preparations. They do not constitute a time evolution
    through states of different energy. The example uses the effective field
    to ask what the relational distinction could register in the emergent medium.
    """
    k = .5
    y = vectors[:, 2]
    x = y
    rates = []
    energies = []
    for _ in range(4):
        np.testing.assert_allclose(abs(x)**2, 1/3, atol=1e-12)
        np.testing.assert_allclose(np.outer(x, x.conj()), np.outer(y, y.conj()), atol=1e-12)
        rate = 2*np.vdot(y, -1j*k*(y-x)).real
        assert abs(rate + 2*k*np.vdot(y, x).imag) < 1e-12
        assert abs(np.vdot(shift @ y, shift @ x) - np.vdot(y, x)) < 1e-12
        rates.append(float(rate))
        energies.append(k*np.linalg.norm(y-x)**2)
        x = shift @ x
    np.testing.assert_allclose(energies, [0, 1.5, 1.5, 0], atol=1e-12)
    np.testing.assert_allclose(rates, [0, sqrt(3)/2, -sqrt(3)/2, 0], atol=1e-12)
    return tuple(rates)


def clock_orbit():
    """Control. Let both patches answer without imposing a shift

    On one common clock orientation, write X,Y for the two scalar coefficients.
    Use the local force of tests/probes/lump_in_empty_field.py on that orientation,
    and a finite difference link with K=1/2. Begin at X=2 and Y=1. Evolve the
    two coefficients freely. The three real readings P+iQ = 2 conjugate(Y) X
    and D = |X|²−|Y|² satisfy

        P' = βDQ,     Q' = −D(2K+βP),     D' = 2KQ.

    The total N is five and β = g₀−g₁/3+κN. Both P²+Q²+D² and (P+2K/β)²+Q²
    are constant. The circle in P,Q stays inside radius five, so D stays
    positive and the turn continues. Read three marks only after solving.
    The amounts and link energy coincide at the two intermediate marks.
    Which way Y is exchanging with X distinguishes them in the present.
    The orbit also admits four marks. It supplies a readable recurrence
    without selecting a privileged number of marks.
    """
    from scipy.integrate import solve_ivp
    from scipy.optimize import brentq
    from lump_in_empty_field import A, KAPPA

    k, kappa, total = .5, KAPPA, 5.
    local = 2*A
    beta = local + kappa*total
    assert 4 + 4*k/beta < total

    def evolve(t, xy):
        n = abs(xy)**2
        return -1j*(k*(xy-xy[::-1]) + (local*n + kappa*n**2)*xy)

    solution = solve_ivp(evolve, (0., 1.), [2+0j, 1+0j], dense_output=True,
                         method="DOP853", rtol=1e-12, atol=1e-13, max_step=.01)
    assert solution.success

    def reading(t):
        x, y = solution.sol(t)
        pair = 2*y.conjugate()*x
        return pair.real, pair.imag, abs(y)**2

    grid = np.linspace(0., 1., 501)
    p, q, n = reading(grid)
    assert np.max(abs((p+2*k/beta)**2 + q*q - (4+2*k/beta)**2)) < 1e-9
    assert np.max(abs(p*p + q*q + (total-2*n)**2 - total**2)) < 1e-9
    # Count crossings of the reference ray in the measured pair alone.
    angle = -np.unwrap(np.angle(p+1j*q))
    assert np.min(np.diff(angle)) > 0 and angle[-1] > 2*pi

    def marks(count):
        times = [0.]
        for target in 2*pi*np.arange(1, count+1)/count:
            j = np.searchsorted(angle, target)

            def crossing(t):
                a, b, _ = reading(t)
                return a*np.sin(target) + b*np.cos(target)

            times.append(brentq(crossing, grid[j-1], grid[j]))
        return np.array(times)

    times = marks(3)
    assert abs(times[-1] - marks(4)[-1]) < 1e-10
    p, q, n = reading(times)
    np.testing.assert_allclose([p[0], q[0], n[0]], [p[-1], q[-1], n[-1]], atol=1e-9)
    assert abs(n[1]-n[2]) < 1e-9 and abs(p[1]-p[2]) < 1e-9
    assert q[1] < 0 < q[2] and abs(q[1]+q[2]) < 1e-9
    return times, n, -k*q


def resistance():
    """Control. Physical resistance to deformation

    In the squared overlap model, let A and C each have contact .99 with
    B. Their unit profiles each project √.99 along B. Even if the remainders
    point opposite ways, A·C ≥ .99−.01. Shared participation rules out zero
    contact. Yet moving a whole boundary and updating all memberships together
    gives another consistent partition. Consistency alone assigns no cost.

    For a cost, use the effective energy in the repo's lump stability model
    (tests/probes/lump_stability.py).
    Take a spherical profile with gradient energy K. Scale one axis by s>0
    and both others by 1/√s. Volume, total amount and all local energy
    integrals agree. The three equal gradient contributions acquire factors
    1/s², s, s. The extra energy in units of K is

        (1/s² + 2s − 3)/3 = (s−1)²(2s+1)/(3s²).

    This tests a deformation of a bound pattern. The gradient law supplies
    physical resistance here.
    """
    p = Fraction(99, 100)
    lower = (p-(1-p))**2
    assert lower == Fraction(9604, 10000)
    costs = []
    for s in (Fraction(9, 10), Fraction(1), Fraction(11, 10)):
        cost = (1/s**2 + 2*s - 3)/3
        assert cost == (s-1)**2*(2*s+1)/(3*s**2)
        assert (cost > 0) == (s != 1)
        costs.append(float(cost))
    return float(lower), tuple(costs)
