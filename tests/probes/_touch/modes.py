"""Independent shift constructions and the comparison of their eigenspaces."""

from math import pi, sqrt

import numpy as np

from .wave import contrast


def touch_modes(shift):
    """T6  First route to the eigenstates, from the present contact network

    Use the observed answer to each active input as a column of S. The empty
    selection remains a separate fixed reading. Adding it as a fourth basis
    vector would add one to every trace. A,B,C are the three positions of the
    reading. They are not the eigenvectors. An eigenvector is a pattern of
    weights on those positions that the shift preserves up to a factor.

    Follow a weight around one full cycle. Its factor must satisfy λ³ = 1.
    The uniform mode and the conjugate pair exhaust the space. The uniform
    mode counts occupancy. The pair describes two orientations of contrast.
    A single current selection can be analysed in that basis without three
    physical phases coexisting. Numerically diagonalize the observed shift
    before obtaining any information from the group theory route.
    """
    identity = np.eye(len(shift))
    traces = tuple(int(np.trace(np.linalg.matrix_power(shift, k))) for k in range(1, 4))
    assert traces == (0, 0, 3)
    assert np.array_equal(shift @ shift.T, identity)
    values, states = np.linalg.eig(shift)
    projectors = []
    for value, vector in zip(values, states.T):
        assert abs(value**3 - 1) < 1e-12
        projector = np.outer(vector, vector.conj())
        # Independent formula for the eigenspace, insensitive to eigenvector phase.
        formula = (identity + value.conjugate()*shift + value*shift.T)/3
        np.testing.assert_allclose(projector, formula, atol=1e-12)
        projectors.append(projector)
    np.testing.assert_allclose(sum(projectors), identity, atol=1e-12)
    return traces, values, projectors


def su3_modes():
    """T7  Second route, from the repo's SU(3) child

    Start again at Gate 2, the SU(3) stabilizer in G₂. An element commuting
    with a diagonal SU(3) matrix of distinct entries is diagonal. Commuting
    with the two coordinate plane turns below equates all three diagonal
    entries. Determinant one then gives z³ = 1. Each such scalar really does
    commute with all of SU(3).

    The central scalar zI and the sector changing shift are different operators.
    A sector q carries character z^q. Insertion of the fundamental multiplies
    that character by z. At the repo's chosen level check all integrable weights
    (a,b) by charge a+2b modulo three, as in tests/probes/bookkeeping.py.
    Choose the charge one member of the lightest conjugate pair. This orients
    the sector order. Reversing it exchanges the two nonconstant modes.

    Fourier analysis of the centre labels gives v_k(q) = z^(-kq)/√3.
    These are obtained from the characters alone. Compare their rank one
    projectors with the first route so a choice of phase or eigenvector order
    cannot manufacture a match.
    """
    # Load the engine only after the live network has produced its own modes.
    from echo_ladder import LEVEL, PRIMARIES, weight
    from interference import root

    n = 3  # SU(3) defining representation, independent of the touch calculation
    tests = (np.diag([1, 1j, -1j]),
             np.array([[0, -1, 0], [1, 0, 0], [0, 0, 1]]),
             np.array([[1, 0, 0], [0, 0, -1], [0, 1, 0]]))
    for u in tests:
        np.testing.assert_allclose(u.conj().T @ u, np.eye(n), atol=1e-12)
        assert abs(np.linalg.det(u) - 1) < 1e-12
    basis = np.eye(n*n).reshape(-1, n, n)
    commutators = np.stack([(basis @ u - u @ basis).reshape(n*n, -1) for u in tests])
    assert np.linalg.matrix_rank(np.hstack(commutators)) == n*n - 1
    assert LEVEL == root.k_SU3
    charged = []
    for a, b in PRIMARIES:
        charge = (a + 2*b) % n
        if charge:
            charged.append((weight((a, b)), charge, (a, b)))
    lowest = min(charged)[0]
    lightest = {q: rep for h, q, rep in charged if h == lowest}
    assert lowest == root.h10 and lightest == {1: (1, 0), 2: (0, 1)}
    step = next(q for q, rep in lightest.items() if rep == (1, 0))
    labels = np.arange(n)
    chars = np.exp(2j*pi*labels/n)
    shift = np.eye(n)[:, (labels + step) % n]
    vectors = np.exp(-2j*pi*np.outer(labels, labels)/n)/sqrt(n)
    np.testing.assert_allclose(shift @ vectors, vectors * chars, atol=1e-12)
    np.testing.assert_allclose(vectors.conj().T @ vectors, np.eye(n), atol=1e-12)
    return shift, chars, vectors


def spectrum(shift, touch, group):
    """T8  Where the routes meet and what fixes the gaps

    Both routes now name the starting role 0 and orient the forward change as +1.
    The same shift has the same three one dimensional eigenspaces. Counting
    insertions has no implicit duration. A forward insertion paired with its
    inverse already returns at order two.

    If a Hermitian observable Δ is unchanged by choosing a different starting
    label, its entries are constant under shifting row and column together.
    There are three offsets. Hence Δ = aI + bS + conjugate(b) S† and

        Δ_k = a + 2|b| cos(arg b + 2πk/3).

    Here is the direct link to the wave measurement. Put the present fractions
    of core, whole and ring in a column f. Let V contain the three normalized
    eigenvectors in the convention above. Then

        √3 V† f = (occupancy, Z, conjugate(Z)).

    The quantities measured before introducing SU(3) are exactly the three
    mode coefficients in this normalization. For a real reading the last two
    are conjugates. The empty reading has all three zero. A balanced active
    group retains its uniform mode even when both contrasts vanish.

    Requiring invariance under reversal as well makes b real and two gaps
    coincide. Three different gaps therefore tell the cycle from its inverse.
    Use the engine's B/A and θ only now to check its particular lepton reading,
    with the labels k = 1,2,0 for e,μ,τ. Q₀ uses the positive gaps before the
    Web corrections. The coefficients, the group, its level and the particle
    names are the engine's (interference/root.py).
    """
    from circulant_normalization import koide_Q
    from interference import root

    _, values, projectors = touch
    sector, chars, vectors = group
    assert np.array_equal(shift, sector)
    assert np.array_equal(shift, np.roll(np.eye(3), 1, axis=0))
    measured = []
    for k, value in enumerate(chars):
        matches = np.flatnonzero(abs(values - value) < 1e-12)
        assert len(matches) == 1
        measured.append(projectors[matches[0]])
        np.testing.assert_allclose(measured[-1], np.outer(vectors[:, k], vectors[:, k].conj()),
                                   rtol=0, atol=1e-12)
    # Prove the reading identity on a basis, so it holds for every group size.
    z = np.array([contrast(1, 0), contrast(1, 1), contrast(0, 1)])
    readings = np.stack((np.ones(3), z, z.conj()))
    np.testing.assert_allclose(sqrt(3)*vectors.conj().T, readings, atol=1e-12)
    np.testing.assert_allclose(3*np.stack([p[0] for p in measured]), readings, atol=1e-12)
    np.testing.assert_allclose(readings @ np.full(3, 1/3), [1, 0, 0], atol=1e-12)
    eye = np.eye(len(shift))
    assert np.linalg.matrix_rank(np.kron(shift, eye) - np.kron(eye, shift.T)) == 6
    assert np.array_equal(shift + shift.T, np.ones_like(shift) - eye)
    assert len(np.unique(np.round(np.linalg.eigvalsh(shift + shift.T), 10))) == 2
    b = 0.5 * root.BA_ratio * np.exp(1j*float(root.h10))
    delta = eye + b*shift + b.conjugate()*shift.T
    np.testing.assert_allclose(delta, delta.conj().T, atol=1e-12)
    np.testing.assert_allclose(delta @ shift, shift @ delta, atol=1e-12)
    gaps = {}
    for name, projector in zip(("tau", "e", "mu"), measured):
        gap = np.trace(delta @ projector)
        assert abs(gap.imag) < 1e-12 and gap.real > 0
        np.testing.assert_allclose(delta @ projector, gap*projector, rtol=0, atol=1e-12)
        assert abs(gap.real - root.LEPTON_GAPS[name]) < 1e-12
        gaps[name] = float(gap.real)
    assert len(set(gaps.values())) == 3
    q0 = koide_Q(np.array(list(gaps.values())))
    assert abs(q0 - float(root.Q0)) < 1e-12
    return gaps, q0
