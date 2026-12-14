"""Controls on three and seven: joined cycles and the engine's octonion table."""

from itertools import combinations, permutations, product

import numpy as np

from .competition import full_cycles, orbit, response_table, subsets


def matrix(n, links):
    m = np.zeros((n, n), dtype=np.int64)
    for i, j in links:
        m[i, j] = m[j, i] = 1
    return m


def codes(b):
    """One integer per binary matrix, bit i*n+j for entry (i, j)."""
    size = b.shape[1] * b.shape[2]
    return (b.reshape(len(b), size) @ (1 << np.arange(size))).tolist()


def continuing(m, n):
    """For each pair of wirings, the link sets B under which each side continues.

    The larger side continues iff some C has B = CD + AC and BᵀC = 0. The smaller
    side continues iff some C' has Bᵀ = C'A + DC' and BC' = 0.
    """
    k = m * n
    bits = (np.arange(1, 1 << k)[:, None] >> np.arange(k)) & 1
    c, cp = bits.reshape(-1, m, n), bits.reshape(-1, n, m)
    table = {}
    for left, right in product(full_cycles(m), full_cycles(n)):
        a, d = matrix(m, left), matrix(n, right)
        b = (c @ d + a @ c) % 2
        every = codes(b)
        assert len(set(every)) == len(every) and min(every) > 0  # one C for each nonzero B
        large = b[~((b.transpose(0, 2, 1) @ c) % 2).any(axis=(1, 2))]
        b = ((cp @ a + d @ cp) % 2).transpose(0, 2, 1)
        small = b[~((b @ cp) % 2).any(axis=(1, 2))]
        table[left, right] = set(codes(small)), set(codes(large))
    return table


def direct(m, n):
    """Run every joined pair from every start in which both groups are active."""
    found, kept = {}, [0, 0]
    ports = tuple(product(range(m), range(m, m + n)))
    views = (lambda s: s & ((1 << m) - 1)), (lambda s: s >> m)
    for left, right in product(full_cycles(m), full_cycles(n)):
        rules = response_table(m, left), response_table(n, right)
        inner = left + tuple((i + m, j + m) for i, j in right)
        for links in subsets(ports):
            if not links:
                continue
            joint = response_table(m + n, inner + links)
            seen = [False, False]
            for x, y in product(range(1, 1 << m), range(1, 1 << n)):
                _, cycle = orbit(joint, x | (y << m))
                for side, (rule, view) in enumerate(zip(rules, views)):
                    if any(map(view, cycle)) and all(rule[view(s)] == view(joint[s]) for s in cycle):
                        kept[side] += 1
                        seen[side] = True
            found[left, right, sum(1 << (i * n + j - m) for i, j in links)] = tuple(seen)
    return found, tuple(kept)


def linked():
    """Control. Which cycle continues when two are joined

    Join two full cycles by lasting reciprocal links B. Over binary marks
    x' = Ax + By and y' = Dy + Bᵀx, with A and D the two wirings. The larger
    cycle continues when y keeps its own steps. Then Bᵀx vanishes on the joint
    cycle and the marks of the smaller group follow the larger, x = Cy, with

        CD + AC = B,     BᵀC = 0.

    CᵀC commutes with D, and its rank is below the size of D, so it vanishes,
    and CᵀAC with it. For every u in the image of C this gives u·u = 0 and
    u·Au = 0. The second is the sum of the self contacts of the places u marks.

    A cycle of three has two places and exactly one of them touches itself.
    The only u marks both places and u·Au = 1. So a larger cycle joined to a
    three never continues. With three or more places two are alike in self
    contact, u marks that pair, and a larger cycle can continue.

    The count runs over every wiring and every nonzero set of links. For three
    with seven it is compared with a direct run from every start.
    """
    assert all(matrix(2, w).trace() == 1 for w in full_cycles(2))
    assert all(len(set(matrix(3, w).diagonal().tolist())) == 2 for w in full_cycles(3))
    counts = {}
    for m, n in ((2, 3), (2, 4), (3, 4)):
        table = continuing(m, n)
        total = len(table) * ((1 << m * n) - 1)
        small, large = (sum(len(pair[side]) for pair in table.values()) for side in (0, 1))
        counts[(1 << m) - 1, (1 << n) - 1] = total, small, large
        if (m, n) == (2, 3):
            found, kept = direct(m, n)
            assert kept == (924, 0) and len(found) == total
            for (left, right, code), seen in found.items():
                assert seen == tuple(code in side for side in table[left, right])
    assert counts == {(3, 7): (1512, 144, 0), (3, 15): (48960, 5184, 0),
                      (7, 15): (4717440, 32256, 17280)}
    return counts


def units(mul, dim):
    """Index and sign of every product of two basis units."""
    e = np.eye(dim)
    index, sign = np.zeros((2, dim, dim), dtype=int)
    for i, j in product(range(dim), repeat=2):
        z = mul(e[i], e[j])
        k = int(np.argmax(abs(z)))
        assert np.count_nonzero(abs(z) > 1e-12) == 1 and abs(abs(z[k]) - 1) < 1e-12
        index[i, j], sign[i, j] = k, round(z[k])
    return index, sign


def octonion_table():
    """Control. The seven on the engine's octonion table

    Three independent selections give seven active roles and seven closed
    threes. The engine's octonion units (interference/searchlight/octonions.py)
    have the same table. The seven units can be labelled by the nonzero bit triples so
    that e_a e_b = ± e_(a XOR b), and the closed threes are its seven lines.

    A change of the units is a permutation with signs that preserves the
    product. Keep e₇, the direction the engine's SU(3) leaves fixed. The three
    lines through e₇ pair the other six units as (1,2), (3,4), (5,6). These are
    the engine's z₁, z₂, z₃. Every change that keeps e₇ is unitary with
    determinant one on them. Every change that also moves all three pairs has
    tr S = tr S² = 0 and tr S³ = 3. The only scalar among the changes that
    keep e₇ is 1, so the centre of SU(3) is not a change of the units.

    Double the table once more with the engine's own doubling. The fifteen
    units hold 35 closed threes and 15 closed sevens. Every three keeps
    |xy| = |x||y| on its span. Eight of the sevens keep it.
    """
    import _bootstrap  # noqa: F401
    from interference.searchlight import octonions

    index, sign = units(octonions._oct_mul, 8)
    lines = {frozenset(t) for t in octonions.FANO_TRIPLES}
    assert lines == {frozenset((i, j, index[i, j])) for i, j in combinations(range(1, 8), 2)}
    pairs = sorted(tuple(sorted(line - {7})) for line in lines if 7 in line)
    assert pairs == [(1, 2), (3, 4), (5, 6)]
    orders = [(0,) + p for p in permutations(range(1, 8))]
    labels = sum(all(p[index[i, j]] == p[i] ^ p[j] for i in range(8) for j in range(8)) for p in orders)
    changes = []
    for p in orders:
        if any(frozenset(p[i] for i in line) not in lines for line in lines):
            continue
        for signs in product((1, -1), repeat=7):
            s = (1,) + signs
            if all(p[index[i, j]] == index[p[i], p[j]]
                   and s[index[i, j]] * sign[i, j] == s[i] * s[j] * sign[p[i], p[j]]
                   for i in range(1, 8) for j in range(1, 8)):
                changes.append((p, s))
    kept = [(p, s) for p, s in changes if p[7] == 7 and s[7] == 1]
    z = np.zeros((6, 3), dtype=complex)  # z_α = (e_{2α-1} − i e_{2α})/√2
    for k in range(3):
        z[2*k, k], z[2*k + 1, k] = np.sqrt(.5), -1j*np.sqrt(.5)
    moving, scalars = [], set()
    for p, s in kept:
        m = np.zeros((6, 6))
        for i in range(1, 7):
            m[p[i] - 1, i - 1] = s[i]
        u = z.conj().T @ m @ z
        assert np.allclose(z.T @ m @ z, 0, atol=1e-12)  # no z̄ part
        assert np.allclose(u.conj().T @ u, np.eye(3), atol=1e-12) and abs(np.linalg.det(u) - 1) < 1e-12
        if np.allclose(u, u[0, 0]*np.eye(3), atol=1e-12):
            scalars.add(complex(np.round(u[0, 0], 9)))
        if all(tuple(sorted((p[a], p[b]))) != (a, b) for a, b in pairs):
            moving.append(u)
    traces = {tuple(complex(np.round(np.trace(np.linalg.matrix_power(u, k)), 9)) for k in (1, 2, 3))
              for u in moving}
    assert (labels, len(changes), len(kept), len(moving)) == (168, 1344, 96, 32)
    assert traces == {(0, 0, 3)} and scalars == {1}

    double = octonions._cd_double(octonions._oct_mul)
    index, _ = units(double, 16)
    threes = {frozenset((i, j, index[i, j])) for i, j in combinations(range(1, 16), 2)}
    sevens = set()
    for start in combinations(range(1, 16), 3):
        family = set(start)
        while True:
            grown = family | ({index[i, j] for i, j in combinations(sorted(family), 2)} - {0})
            if grown == family:
                break
            family = grown
        if len(family) == 7:
            sevens.add(frozenset(family))
    rng = np.random.default_rng(7)

    def keeps(members):
        span = [0] + sorted(members)
        for _ in range(24):
            x, y = np.zeros((2, 16))
            x[span], y[span] = rng.standard_normal((2, len(span)))
            if abs(np.linalg.norm(double(x, y)) - np.linalg.norm(x)*np.linalg.norm(y)) > 1e-9:
                return False
        return True

    doubled = (len(threes), sum(map(keeps, threes))), (len(sevens), sum(map(keeps, sevens)))
    assert doubled == ((35, 35), (15, 8))
    return dict(labels=labels, changes=len(changes), kept=len(kept), moving=len(moving),
                traces=(0, 0, 3), threes=doubled[0], sevens=doubled[1])
