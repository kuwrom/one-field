"""Elementary renewals and the live contact network."""

from itertools import combinations, permutations, product

import numpy as np


def subsets(items):
    for k in range(len(items) + 1):
        yield from combinations(items, k)


def compose(f, g):
    return tuple(f[x] for x in g)


def return_conditions():
    """Check the step from general relations to elementary exchanges.

    A possible path that returns is insufficient. If a power of a finite
    relation restores precisely the identity, paths from different inputs
    can never meet. At each stage they use all available roles, so branching
    would give a wrong return. An exactly returning relation is a permutation.
    """
    for n in range(1, 5):
        identity = tuple(1 << i for i in range(n))
        for rows in product(range(1 << n), repeat=n):
            images = [0]
            for row in rows:
                images += [mask | row for mask in images]
            state = identity
            for step in range(1, 5):  # maximal permutation order for n <= 4
                state = tuple(images[i] for i in state)
                if state == identity:
                    break
            assert (state == identity) == (set(rows) == set(identity))
            if state == identity:
                if all(r & i for r, i in zip(rows, identity)):
                    assert step == 1
                if all(bool(rows[i] & identity[j]) == bool(rows[j] & identity[i])
                       for i, j in combinations(range(n), 2)):
                    assert step <= 2
    for n in range(2, 8):
        identity = tuple(range(n))
        exchanges = []
        for i, j in combinations(identity, 2):
            p = list(identity)
            p[i], p[j] = p[j], p[i]
            exchanges.append(tuple(p))
        for p, q in combinations(exchanges, 2):
            f = compose(p, q)
            if f != compose(q, p):
                assert sum(i != j for i, j in enumerate(f)) == 3
                assert compose(f, compose(f, f)) == identity
    # Exchange whole sets at once and reciprocity permits arbitrary periods.
    for n in range(1, 33):
        identity = tuple(range(n))
        p = tuple(-i % n for i in identity)
        q = tuple((1-i) % n for i in identity)
        assert compose(p, p) == compose(q, q) == identity
        assert compose(q, p) == tuple((i+1) % n for i in identity)


def seven_roles():
    """Test the same renewal conditions on three independent selections."""
    identity = tuple(range(8))
    preserving = []
    for a, b, c in product(identity[1:], repeat=3):
        f = tuple((a if x & 1 else 0) ^ (b if x & 2 else 0) ^ (c if x & 4 else 0) for x in identity)
        if len(set(f)) == 8:
            preserving.append(f)
    moving = [f for f in preserving if all(f[x] != x for x in identity[1:])]

    def powers(f):
        group, g = {identity}, f
        while g != identity:
            group.add(g)
            g = compose(f, g)
        return frozenset(group)

    groups = {powers(f) for f in moving}
    assert (len(preserving), len(moving), len(groups)) == (168, 48, 8)
    assert all(len(group) == 7 for group in groups)
    # Every change other than the identity, with all its renamings, generates all 168.
    inverse = {f: tuple(f.index(x) for x in identity) for f in preserving}
    seen = {identity}
    for f in preserving:
        if f in seen:
            continue
        renamed = {compose(g, compose(f, inverse[g])) for g in preserving}
        seen |= renamed
        span = frontier = renamed
        while frontier:
            frontier = {compose(x, y) for x in frontier for y in renamed} - span
            span = span | frontier
        assert len(span) == len(preserving)
    # Keep the role 7. The other six pair up as x with x XOR 7.
    kept = [f for f in preserving if f[7] == 7]
    pairs = [frozenset((x, x ^ 7)) for x in (1, 2, 3)]
    for left, right in permutations(pairs, 2):
        third = {frozenset((x ^ y, x ^ y ^ 7)) for x in left for y in right}
        assert third == set(pairs) - {left, right}

    def on_pairs(f):
        return tuple(pairs.index(frozenset(f[x] for x in pair)) for pair in pairs)

    turning = [f for f in kept if all(i != j for i, j in enumerate(on_pairs(f)))]
    assert (len(kept), len(turning)) == (24, 8)
    assert {on_pairs(f) for f in turning} == {(1, 2, 0), (2, 0, 1)}
    return len(preserving), len(moving), len(groups), len(kept), len(turning)


def elementary():
    """T3  The operation of order three

    The comparison table has four members including silence. Comparing twice
    with the same member undoes the comparison. The three cycle acts on the
    ROLES in that table. Every renaming of the active roles preserves comparison.
    For nested selections, containment would distinguish the larger set.

    If every role eventually returns exactly under a deterministic rule, no two
    can merge. A common multiple of the return times restores them all. The six
    reversible changes are the identity, three exchanges fixing one role each,
    and two cycles moving every role. Identity and those cycles form the only
    nontrivial proper subgroup preserved by every renaming. No orientation has
    been chosen. Two different elementary exchanges sharing a role give opposite
    cycles in opposite orders. One reciprocal exchange by itself returns in two.
    A pair of simultaneous collections of exchanges can give any period. On n
    roles, i → -i followed by i → 1-i modulo n advances by one. Also, if every
    step allows staying put, any path to another role can be prolonged by waiting.
    No power then restores exactly the identity. Presence and a step of a clock
    are different ideas.

    Keeping activity alive is weaker than recovering every distinction. Even
    the ordered comparison (X,Y) -> (Y,D(X,Y)) sends (X,X) around a formal
    three step orbit using just X and silence. Count distinguishable roles.

    Assign each role a unit
    indicator. The exchanges of a with b and a with c are reflections normal
    to e_a-e_b and e_a-e_c. Their normalized overlap is one half. That number
    measures shared participation in these exchanges. A positive additive weight
    on roles that one step of the cycle leaves unchanged assigns equal shares,
    hence a third each when normalized. Both values depend on normalization.

    Add a selection outside the four in T2. Comparison now gives seven active
    roles. Of the 168 reversible changes that preserve comparison, 48 move
    every active role. Each generates one of eight cyclic groups of order
    seven, with six such changes and the identity. No nontrivial proper
    subgroup is preserved by every renaming, so the conditions select no
    particular cycle of seven. Keep one role. The other six form three
    pairs, and comparing two pairs gives the third. The 8 changes that move
    every pair act on the pairs as the cycle of three and its inverse.
    """
    return_conditions()
    identity = tuple(range(4))
    rules = [(0,) + r for r in product(identity, repeat=3)]
    active = [f for f in rules if all(f[1:])]
    exact = [f for f in active if len(set(f)) == 4]
    moving = [f for f in exact if all(f[i] != i for i in range(1, 4))]
    counts = tuple(map(len, (rules, active, exact, moving)))
    assert counts == (64, 27, 6, 2)
    assert all(f[x ^ y] == f[x] ^ f[y] for f in exact for x, y in product(identity, repeat=2))
    assert all(compose(f, compose(f, f)) == identity for f in moving)
    assert compose(*moving) == identity
    invariant = []
    for items in subsets(exact):
        group = set(items)
        if identity not in group or any(compose(f, g) not in group for f in group for g in group):
            continue
        if all({compose(g, f) for f in group} == {compose(f, g) for f in group} for g in exact):
            invariant.append(group)
    assert invariant == [{identity}, {identity, *moving}, set(exact)]
    exchanges = [f for f in exact if f != identity and f not in moving]
    assert {compose(f, g) for f, g in permutations(exchanges, 2)} == set(moving)
    a, b, c = np.eye(3)
    u, v = a-b, a-c
    assert np.dot(u, v) == np.dot(u, u)/2 == np.dot(v, v)/2
    reflections = [np.eye(3) - np.outer(w, w) for w in (u, v)]
    for left, right in permutations(reflections):
        assert any(np.array_equal(left @ right, np.eye(3)[:, np.array(f[1:])-1]) for f in moving)
    return counts, moving, seven_roles()


def answer(neighbors, current):
    """A region answers iff its neighbors' current marks have odd parity."""
    result = set()
    for site in current:
        result.symmetric_difference_update(neighbors[site])
    return result


def check_registration():
    """Force the binary reply by removing one touch at a time, in every possible order."""
    for degree in (3, 5, 7):
        neighbors = set(range(1, degree + 1))
        star = [neighbors] + [{0} for _ in neighbors]
        # Subsets arrive in order of size. Each deletion must force the same reply.
        replies = {frozenset(): False}
        for touches in map(frozenset, subsets(neighbors)):
            if touches:
                forced = {not replies[touches - {i}] for i in touches}
                assert len(forced) == 1
                replies[touches] = forced.pop()
            assert replies[touches] == (len(touches) % 2 == 1)
            assert replies[touches] == (0 in answer(star, touches))


def branching_network(cycle, depth, degree=3):
    """An undirected polygon with outward trees, or a tree about one edge.

    levels[d][j] contains the d-th shell attached to root j. The graph
    has no directed edges or assigned conductances. Leaves truncate it.
    """
    n = cycle or 2
    assert (cycle == 0 or cycle >= 3) and degree >= 3
    graph = [set() for _ in range(n)]

    def link(i, j):
        graph[i].add(j)
        graph[j].add(i)

    for i in range(n - 1):
        link(i, i + 1)
    if cycle:
        link(0, n - 1)
    levels = [[{i} for i in range(n)]]
    for _ in range(depth):
        layer = []
        for group in levels[-1]:
            children = set()
            for i in group:
                for _ in range(degree - len(graph[i])):
                    children.add(len(graph))
                    graph.append(set())
                    link(i, len(graph) - 1)
            layer.append(children)
        levels.append(layer)
    return graph, levels


def uniform(group, current):
    assert group and (group <= current or group.isdisjoint(current))
    return int(group <= current)


def response_groups(graph, seed):
    """Infer units without distances, layer numbers, or a proposed period.

    Start with the only distinction given, marked versus quiet. Split a group
    if a current group contributing alone makes two members answer differently.
    These single group inputs suffice for arbitrary unions by parity. Refining
    can only increase the number of groups, so a finite network terminates.
    """
    groups = [seed, set(range(len(graph))) - seed]
    while True:
        replies = [answer(graph, group) for group in groups]
        refined = {}
        for index, group in enumerate(groups):
            for i in group:
                signature = tuple(i in reply for reply in replies)
                refined.setdefault((index, signature), set()).add(i)
        if len(refined) == len(groups):
            return groups
        groups = list(refined.values())


def renewal():
    """Enumerate all anonymous neighbor only rules with a silent background."""
    graph, levels = branching_network(3, 9)
    candidates = {}
    for tail in product((0, 1), repeat=3):
        rule = (0,) + tail
        current = {0, 1}
        observed = []
        for t in range(10):
            observed.append(tuple(uniform(layer[0] | layer[1], current)
                                  for layer in levels[:2]))
            if t < 9:
                current = {i for i, ns in enumerate(graph) if rule[len(ns & current)]}
        if observed[:4] == [(1, 0), (1, 1), (0, 1), (1, 0)]:
            symbols = {(1, 0): "A", (1, 1): "B", (0, 1): "C", (0, 0): "-"}
            trace = "".join(symbols[pair] for pair in observed)
            assert trace == ("ABCABCABCA" if rule[3] else "ABCAABCAAB")
            candidates[rule] = trace
    assert len(candidates) == 2
    return candidates


def live_source(moving):
    """T4  The network produces one state at a time

    A touch registers if removing it changes the response. Here we ask for
    every touch to register, whatever the other touches. With two possible
    answers and a quiet response to no touches, each removal forces the
    opposite answer. Check every subset of 3, 5 and 7 neighbours. Every
    order of removal gives the same rule. Odd counts give an active reply.

    Each marked place contributes its set of neighbours. Taking the symmetric
    difference of these sets gives exactly the places with an odd count.
    All places answer together using only the current marks.

    Join three places in a triangle. Give each an outward neighbor with two more
    neighbors, and continue branching. Every interior contact is reciprocal.
    Mark the ends of one edge once. The third corner gets two equal replies and
    stays quiet. Sibling branches start alike and answer alike, so each parent
    gets a pair of equal replies from outside. The responding branches depend
    on which edge we mark. That is a sense in which a carrier emerges within an
    assumed network. No assertion about the shape of physical space is needed.

    Call the two ends together the core and their two outward neighbors the
    ring. In A the core renews itself through the other end and marks the ring.
    In B both participate. Now the core receives two matching contributions and
    goes quiet. In C the ring alone renews the core. With current marks x,y the
    window answers (x XOR y, x). The positions stay put. What differs between
    A and B is the current involvement of the surroundings.

    Can the window answer as one unit? Require p(F(s)) = T(p(s)) on an invariant
    family of arrangements s, where p reads the window, F resolves every touch
    and T acts on readings. Enumerate the five outside inputs to the window.
    The third corner must be quiet and each child pair must agree. Symmetry of
    the matching branches preserves these conditions indefinitely in this family.
    The first return belongs to a group while its wider surroundings can change.

    Starting from the marked edge, classify sites by their responses to each
    group acting alone. Split groups until all members of each group respond
    alike. This recovers the ring and successive groups without specifying
    their size or distance from the initial edge.

    Two rules make the same first turn. What happens on the second?

    Of the eight anonymous neighbor rules silent at zero, only 'Exactly one'
    and 'Odd' begin ABCA. At the renewed A, the ring now gets three
    contributions in place of one. Under 'Exactly one', removing one of
    the three leaves the reply quiet. That touch goes unregistered.
    'Exactly one' produces ABCAABCA. 'Odd' produces ABCABCAB.
    The second turn separates an apparent return from persistent renewal.
    """
    check_registration()
    graph, levels = branching_network(3, 6)
    core = {0, 1}
    groups = response_groups(graph, core)
    # The new responders to the marked edge give a candidate ring.
    ring = answer(graph, core) - core
    assert ring in groups
    assert all(row[0] | row[1] in groups for row in levels)
    assert set.union(*(row[2] for row in levels)) in groups
    assert len(groups) == len(levels) + 1
    # Compare the full update with the quotient on every union of those units.
    for parts in subsets(groups):
        selected = set().union(*parts)
        result = answer(graph, selected)
        assert all(g <= result or g.isdisjoint(result) for g in groups)
    window = core | ring
    outside = set.union(*(graph[i] for i in window)) - window
    assert len(outside) == 5
    selections = (set(), core, ring, window)  # least significant bit is core
    # Infer each column from the live graph with a quiet exterior.
    f = tuple(selections.index(answer(graph, s) & window) for s in selections)
    assert f in moving
    counts = []
    for index, s in enumerate(selections):
        matches = 0
        for hidden in subsets(sorted(outside)):
            extra = set(hidden)
            seen = answer(graph, s | extra) & window
            matched = seen == selections[f[index]]
            paired = all(len(extra & g) % 2 == 0 for g in levels[2][:2])
            assert matched == (2 not in extra and paired)
            matches += matched
        counts.append(matches)
    assert counts == [4]*4
    roles = (1, 3, 2)  # A, B, C
    shift = np.eye(len(roles), dtype=int)[:, [roles.index(f[x]) for x in roles]]
    return shift, counts, renewal(), tuple(sorted(map(len, groups)))
