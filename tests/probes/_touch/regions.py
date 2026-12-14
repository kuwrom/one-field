"""Measured regions, shared support and the six place control."""

from fractions import Fraction
from itertools import combinations, product
from math import sqrt

import numpy as np


def amount():
    """T1  Distinction and measurement

    Regions can differ in position while all local measurements agree.
    Their joint responses may still differ. If every joint response also
    agrees, the measurements cannot distinguish them. Choosing a region
    for analysis does not establish that it responds as a unit.

    A description without distinctions implies no initial time. Fluctuations
    require possible differences and an order of change. A deterministic
    update that preserves a symmetry also preserves it on every iteration.

    On the unit interval, x and x² preserve order, containment and contact.
    The corresponding additive measures assign different values to the left
    half. Contact alone therefore leaves the measure undetermined.
    """
    cuts = [Fraction(i, 8) for i in range(9)]
    patches = list(combinations(cuts, 2))

    def relations(a, b, c, d):
        lo, hi = max(a, c), min(b, d)
        return a <= c <= d <= b, lo <= hi, lo < hi

    for p, q in product(patches, repeat=2):
        ends = p + q
        assert relations(*ends) == relations(*(x*x for x in ends))
    for a, b, c in combinations(cuts, 3):
        assert b*b - a*a + (c*c - b*b) == c*c - a*a
    assert (len(patches)**2, cuts[4], cuts[4]**2) == (1296, Fraction(1, 2), Fraction(1, 4))
    return len(patches)**2, (cuts[4], cuts[4]**2)


def distinctions(n):
    """T2  A difference can itself be touched

    Two selections touch if they share a nonempty part. Every nonempty
    selection touches itself and has zero difference from itself. For
    nested selections A ⊂ B, a probe may touch both while one of its
    parts touches only B. Testing the parts can reveal this difference.

    If a connected space is covered by nonempty open regions, the graph
    linking overlapping regions is connected. A split would separate the
    space into two disjoint open sets. The comparison below requires no
    topology and applies to arbitrary sets.

    Find Z such that every probe R touches Z exactly when some part of R
    touches just one of X and Y. A portion in X alone or Y alone witnesses
    the difference. Thus Z is the symmetric difference D(X,Y).
    Two different candidates would be separated
    by a part of one outside the other. This assumes remainders are admissible and
    probes can separate them. It requires no smallest region.

    Pick any two distinct nonempty selections A and B. C = D(A,B) differs from
    both and is nonempty. D(B,C) = A and D(C,A) = B. Self-comparison gives the
    empty selection. These four already close, so every minimal family closed
    under comparison with two distinct active members has three active members.
    Starting with one selection yields only itself and the empty selection.
    A comparison cannot draw a first boundary between places all inputs treat alike.

    The finite check infers Z from all subprobes before comparing it with
    bitwise XOR. For A ⊂ B, A and C are disjoint and D(A,C) = B.
    Closure under comparison alone implies no change over time.
    """
    questions = [r for r in product((0, 1), repeat=4)
                 if r[0] == r[3] == 0 and r[1] == r[2] and any(r)]
    assert questions == [(0, 1, 1, 0)]  # neither, right only, left only, both
    parts = range(1 << n)
    touch = {x: frozenset(r for r in parts if r & x) for x in parts}
    identify = {profile: x for x, profile in touch.items()}
    assert len(identify) == len(parts)
    inside = {r: frozenset(s for s in parts if s and s & r == s) for r in parts}
    local = {(r, x): inside[r] & touch[x] for r, x in product(parts, repeat=2)}
    pairs = nested = missed = 0
    for x, y in product(parts, repeat=2):
        witnesses = frozenset(r for r in parts if local[r, x] != local[r, y])
        z = identify[witnesses]
        assert z == x ^ y and y ^ z == x and z ^ x == y
        family = {0, x, y, z}
        assert all(a ^ b in family for a, b in product(family, repeat=2))
        if x and y and x != y:
            assert len(family) == 4
            pairs += 1
        elif x == y:
            assert inside[x] <= touch[x] and (x in touch[x]) == bool(x)
            assert not witnesses and z == 0
            assert family == {0, x}
        circles = bool(x and x != y and x & y == x)
        if circles:
            nested += 1
            assert touch[x] ^ touch[y] not in identify
        for r in parts:
            a, b, c = r & x, r & y, r & z
            assert a ^ b == c and (a != b) == (r in witnesses) == bool(c)
            if circles:
                both = bool(a and c)
                assert (len({0, a, b, c}) == 4) == both
                assert ((bool(a) != bool(b)) != bool(c)) == both
                missed += both
    return pairs, nested, missed


def shared_support():
    """Control. What makes a region a unit

    When groups share a part, their responses must agree on that part.

    Try simultaneous support with no order. As a separate example suppose
    two places touch exactly when at least two others touch both. Two groups of
    four sharing one member solve that constraint. The shared member has six
    contacts, the others three. No special rule designated a centre. No contact
    needs its own earlier value. Uniform silence also solves the constraint.
    Give all seven places four contacts each. With simultaneous updates one
    arrangement cycles its partners while every total stays four. Another makes
    unequal readings visible. The difference was in the shared partners.
    Update one link at a time instead. Every actual change increases twice the
    triangle count minus three times the edge count, so cycling is impossible
    on a finite graph. Order matters. The threshold is used in this example only.

    A stronger test for an effective unit is whether every internal arrangement
    giving the same reading also gives the same next reading in its environment.
    If so, we can predict the group's next response without tracking each member.

    Even identical pair readings can hide a distinction. For three real profiles
    p,q,r, compare squared overlaps. Changing any representative's sign leaves
    them invariant. The product (p·q)(q·r)(r·p) is invariant too, since every
    representative occurs twice. Yet it can have either sign at fixed squared
    overlaps. Choose p and q to point towards each other. In one arrangement
    their difference lies along r, in the other it is perpendicular to r.
    What differs is how all three comparisons fit together.
    """
    graph = [set() for _ in range(7)]
    for group in (range(4), range(3, 7)):
        for i, j in combinations(group, 2):
            graph[i].add(j)
            graph[j].add(i)

    def resolve(g):
        return [{j for j in range(len(g)) if i != j and len(row & g[j]) >= 2}
                for i, row in enumerate(g)]

    empty = [set() for _ in graph]
    assert resolve(graph) == graph and resolve(empty) == empty
    circle = [{(i+j) % 7 for j in (-2, -1, 1, 2)} for i in range(7)]
    other = [set(range(3, 7)) for _ in range(3)]
    other += [set(range(3)) | {partner} for partner in (4, 3, 6, 5)]
    assert list(map(len, circle)) == list(map(len, other)) == [4]*7
    assert resolve(circle) != circle and resolve(resolve(resolve(circle))) == circle
    assert list(map(len, resolve(circle))) == list(map(len, resolve(resolve(circle)))) == [4]*7
    assert list(map(len, resolve(other))) == [2]*3 + [3]*4
    assert list(map(len, resolve(resolve(other)))) == [0]*3 + [3]*4
    for i, j in combinations(range(len(graph)), 2):
        changed = [row.copy() for row in graph]
        changed[i] ^= {j}
        changed[j] ^= {i}
        assert (j in resolve(changed)[i]) == (j in graph[i])
    for sign in (-1, 1):
        profiles = np.array([[1, 1, 0], [1, 0, 1], [0, 1, sign]]) / sqrt(2)
        p, q, r = profiles
        assert abs(((p-q) @ r)**2 - (1-sign)/2) < 1e-12
        for signs in product((-1, 1), repeat=3):
            oriented = np.array(signs)[:, None] * profiles
            gram = oriented @ oriented.T
            overlaps = gram[[0, 1, 2], [1, 2, 0]]
            np.testing.assert_allclose(overlaps**2, .25, atol=1e-12)
            assert abs(np.prod(overlaps) - sign/8) < 1e-12
    return tuple(map(len, graph))


def responding_regions():
    """Control. A boundary found by asking who answers together

    Use a graded model. It uses amounts. Given two
    places, compare their full lists of present partners by normalized overlap
    U. Let their resolved contact be U². Why try a square? If the reply to a
    ratio is continuous, increasing and multiplicative, it has form U^p. For
    a Gaussian reach of width σ the overlap has width √2 σ. Reproducing the
    reach then requires p=2 and leaves σ free. This illustrates the extra
    assumptions behind a length. The comparison in T2 uses no such law.

    Start with equal reaches on a periodic interval. Exchange some partners
    of four patches while preserving EVERY place's unordered list of strengths.
    Even untouched rows can now give different replies. A consistent renaming
    everywhere leaves the readings equal. The partial exchange is the supplied
    fluctuation. It changes who shares which contacts before any total changes.

    Resolve repeatedly. Only afterwards, group identical responses. A group
    G whose members all have the indicator of G as their contact profile
    answers a test profile h with (Σ_G h)² / (|G| Σ_all h²). Pooling emerges
    from shared participation. At exact separation the groups cannot transmit
    between one another. This experiment finds units. T4 asks how a
    coupled group can sustain a changing response.
    """
    def resolve(w):
        joint = w @ w.T
        return joint**2 / np.outer(joint.diagonal(), joint.diagonal())

    counts = []
    for n in (64, 128, 256):
        x = np.arange(n)*16/n
        distance = abs(x[:, None]-x)
        uniform = np.exp(-.5*np.minimum(distance, 16-distance)**2)
        a, b, c, d = (np.arange(n//64) + i*n//64 for i in (24, 27, 29, 32))
        perm = np.arange(n)
        perm[b], perm[c] = c[::-1], b[::-1]
        assert np.ptp(resolve(uniform[np.ix_(perm, perm)]).mean(axis=1)) < 1e-12
        w = uniform.copy()
        ends, middle = np.r_[a, d], np.r_[b, c]
        w[np.ix_(ends, middle)] = uniform[np.ix_(ends, perm[middle])]
        w[np.ix_(middle, ends)] = w[np.ix_(ends, middle)].T
        unchanged = (w == uniform).all(axis=1)
        assert np.array_equal(np.sort(w, axis=1), np.sort(uniform, axis=1))
        assert np.ptp(resolve(w)[unchanged].mean(axis=1)) > 1e-4
        for _ in range(48):
            w = resolve(w)
        _, labels = np.unique(np.rint(w), axis=0, return_inverse=True)
        labels = labels.ravel()
        partition = (labels[:, None] == labels).astype(float)
        assert np.max(abs(w-partition)) < 1e-8
        h = 1 + x
        replies = (w @ h)**2 / ((w*w).sum(axis=1) * (h @ h))
        counts.append(len(set(labels)))
        for label in set(labels):
            members = labels == label
            pooled = h[members].sum()**2 / (members.sum() * (h @ h))
            assert np.max(abs(replies[members]-pooled)) < 1e-8
    assert counts == [6, 6, 6]
    return tuple(counts)


def resolution():
    """Control. Measurement resolution

    We vary the size of the regions used for averaging while holding the
    contact network fixed.

    Let W be a symmetric local average. First average a disturbance x, then
    compare those averages inside each neighborhood. The total weighted variance
    is ‖Wx‖² − ‖W²x‖². Returning those differences through the same contacts
    gives L = W² − W⁴. A mode retaining fraction a of its squared size under W
    gets feedback a(1−a). Shared agreement and differences erased at once get
    none. Intermediate scales can grow if we supply enough gain.

    For a unit reading u and symmetric reply M, write Mu = αu + βv with v a
    perpendicular unit profile. Then u·M²u − (u·Mu)² = β². This measures the
    coupling missed by watching u alone. Two inputs ±v look identical at u
    and give opposite replies there. A symmetric real M also has tr M² > 0
    unless M vanishes. It cannot itself be the directed three role shift.

    Four regional averages remain zero throughout the run. Eight reveal
    a growing disturbance in the same data. The gain rule amplifies a
    supplied variation. It sends a uniform state to zero and creates no
    variation in it.
    """
    eye = np.eye(24)
    w = (2*eye + np.roll(eye, 1, axis=0) + np.roll(eye, -1, axis=0))/4
    twice = w @ w
    m = 5*(twice - twice @ twice)
    u = eye[0]
    missing = m @ u - (u @ m @ u)*u
    beta = np.linalg.norm(missing)
    v = missing / beta
    assert abs(u @ m @ m @ u - (u @ m @ u)**2 - beta**2) < 1e-12
    assert u @ v == 0 and abs(u @ m @ v - beta) < 1e-12 and beta > 0
    assert not (m @ np.ones(len(u))).any()
    x = 1e-7*np.tile([.5, 1, .5, -.5, -1, -.5], 4)
    for _ in range(128):
        assert abs(x.reshape(4, -1).mean(axis=1)).max() < 1e-12
        x = np.tanh(m @ x)
    assert abs(x.reshape(4, -1).mean(axis=1)).max() < 1e-12
    fine = x.reshape(8, -1).mean(axis=1)
    assert min(abs(fine)) > .4
    return float(beta), float(fine[0])


def contact_count():
    """Control. A cycle of three with fewer than twelve contacts

    A close packing of equal spheres in three dimensions gives twelve contacts.
    The grid, the reach of a contact and the rule for combining contacts are
    separate. The check below is exact. It uses integers.

    Take a square, a hub touching all four corners, and a sixth place touching
    both ends of one edge. To answer a neighbor, average inputs from neighbors
    linked to it. Subtract the corresponding average for the farthest neighbor
    within this local network, averaging ties. These are signed amounts in an
    alternative model. Equal inputs give zero. With a difference, the surviving
    part of the response M can cycle even though no place has twelve contacts.
    """
    edges = [(0, 1), (1, 2), (2, 3), (3, 0), (0, 4), (3, 4)] + [(i, 5) for i in range(4)]
    ports = edges + [(j, i) for i, j in edges]
    doubled = np.zeros((len(ports), len(ports)), dtype=np.int64)
    for row, (i, j) in enumerate(ports):
        neighbors = {b for a, b in ports if a == i}
        adjacent = {a: {b for b in neighbors if (a, b) in ports} for a in neighbors}
        seen = far = {j}
        while seen != neighbors:
            far = set.union(*(adjacent[k] for k in far)) - seen
            assert far
            seen = seen | far
        for src in neighbors:
            def share(k):
                return Fraction(int(src in adjacent[k]), len(adjacent[k]))

            weight = 2*(share(j) - sum(map(share, far))/len(far))
            assert weight.denominator == 1
            doubled[row, ports.index((src, i))] = int(weight)
    assert not doubled.sum(axis=1).any()
    powers = [np.linalg.matrix_power(doubled, j) for j in range(8)]
    assert all(not np.array_equal(powers[j+3], 8*powers[j]) for j in range(4))
    assert np.array_equal(powers[7], 8*powers[4])
    assert not np.array_equal(powers[5], 2*powers[4])
    projection = powers[6]
    assert np.array_equal(projection @ projection, 64*projection)
    assert projection.trace() == 3*64
    return int(projection.trace()) // 64
