"""Formation and survival of three and seven step closures."""

from collections import Counter
from itertools import combinations, combinations_with_replacement, permutations, product

from .network import answer, subsets


def contacts(n):
    return tuple(combinations_with_replacement(range(n), 2))


def response_table(n, links):
    """Return a lookup table for the same odd parity reply at every place."""
    neighbors = [set() for _ in range(n)]
    for i, j in links:
        neighbors[i].add(j)
        neighbors[j].add(i)
    # Accumulate the same symmetric difference as answer(), packed in bits.
    f = [0]
    for group in neighbors:
        mask = sum(1 << j for j in group)
        f += [x ^ mask for x in f]
    if n <= 3:
        for x, y in enumerate(f):
            sites = {i for i in range(n) if x & (1 << i)}
            assert y == sum(1 << j for j in answer(neighbors, sites))
    return tuple(f)


def orbit(f, x):
    """Unique states before and on the first exact cycle, respectively."""
    pos = {}
    while x not in pos:
        pos[x] = len(pos)
        x = f[x]
    states = tuple(pos)
    return states[:pos[x]], states[pos[x]:]


def full_cycles(n):
    result = []
    for links in subsets(contacts(n)):
        f = response_table(n, links)
        if len(orbit(f, 1)[1]) == (1 << n) - 1:
            result.append(links)
    return result


def formation(n):
    """Sweep all wirings and nonzero starts on the same number of places."""
    counts = Counter()
    for links in subsets(contacts(n)):
        f = response_table(n, links)
        for x in range(1, len(f)):
            transient, cycle = orbit(f, x)
            counts[len(links), len(transient), len(cycle)] += 1
    assert counts.total() == 2**len(contacts(n)) * (2**n - 1)
    return counts


def completion_probabilities(counts, n, p, q):
    """Joint probability of target period AND first repeat before interruption.

    Contacts are independently present with probability p. The first step
    always happens. Each extra step is available with probability q.
    """
    m = len(contacts(n))
    answers = Counter()
    for (k, tail, period), total in counts.items():
        prob = p**k * (1 - p)**(m - k) / (2**n - 1)
        answers[period] += total * prob * q**(tail + period - 1)
    return answers


def formation_sweep():
    periods, shares = {}, {}
    for n in (3, 4, 5):
        counts = formation(n)
        fixed = {k: sum(v for (_, _, r), v in counts.items() if r == k) for k in (3, 7)}
        periods[n] = fixed
        if n == 3:
            assert {k: v for k, v in counts.items() if k[2] in (3, 7)} == {
                (2, 0, 3): 18, (2, 1, 3): 18, (3, 0, 3): 36,
                (3, 0, 7): 42, (4, 0, 7): 42}
            for p, q in ((.25, 1), (.5, 1), (.75, 1), (.5, .9), (.5, .8)):
                w = completion_probabilities(counts, n, p, q)
                share = w[3] / (w[3] + w[7])
                ratio = 3 * (1 - p) * (1 + p + (1 - p) * q) / (7 * p * q**4)
                assert abs(w[3] / w[7] - ratio) < 1e-12
                shares[p, q] = share
    return periods, shares


def autonomous_pairs(links, isolated):
    """Two site subsystems supporting a full three cycle when isolated."""
    for i, j in combinations(range(3), 2):
        if (i, j) not in links or ((i, i) in links) == ((j, j) in links):
            continue
        other = 3 - i - j
        if isolated and any(a != b and other in (a, b) for a, b in links):
            continue
        yield (1 << i) | (1 << j)


def stages(dwell):
    """For every wiring and start, actually run one interval between edits."""
    assert dwell >= 7
    table = {}
    for mask in range(64):
        links = tuple(e for i, e in enumerate(contacts(3)) if mask & (1 << i))
        f = response_table(3, links)
        for start in range(8):
            history = [start]
            for _ in range(dwell):
                history.append(f[history[-1]])
            # Count only genuine periods. A period 3 pair can finish a turn
            # while an unrelated third mark is dying out.
            three = any((start & pair) and ((history[3] ^ start) & pair) == 0
                        for pair in autonomous_pairs(links, True))
            seven = history[7] == start and len(set(history[:7])) == 7
            observed = 3 if three else 7 if seven else None
            _, cycle = orbit(f, start)
            assert three == (len(cycle) == 3)
            assert seven == (len(cycle) == 7)
            table[mask, start] = (history[-1], observed)
    return table


def encounter(seen, target):
    return seen + (target,) if target and target not in seen else seen


def grow(table, mark_first=False):
    """All orders of the six contacts. Seed once at the first contact."""
    totals = Counter()
    for order in permutations(range(6)):
        i, j = contacts(3)[order[0]]
        seeds = ((1 << i) | (1 << j),) if mark_first else range(1, 8)
        for initial in seeds:
            mask, x, seen = 0, initial, ()
            for contact in order:
                mask |= 1 << contact
                x, hit = table[mask, x]
                seen = encounter(seen, hit)
            totals[seen] += 1
    assert totals.total() == (720 if mark_first else 5040)
    return totals


def fluctuate(table, initial):
    """Follow probability mass over every possible sequence of contact flips.

    At each edit, toggle one of the six possible contacts uniformly. End
    scoring on silence or after seeing both periods in order. Neither the
    odd parity response nor the edit process receives the observer's flags.
    """
    active = Counter({(mask, x, ()): 1 / (7 * len(initial))
                      for mask in initial for x in range(1, 8)})
    finished = Counter()
    while active.total() > 1e-12:
        next_mass = Counter()
        for (mask, x, seen), prob in active.items():
            y, hit = table[mask, x]
            seen = encounter(seen, hit)
            if y == 0 or len(seen) == 2:
                finished[seen] += prob
            else:
                for i in range(6):
                    next_mass[mask ^ (1 << i), y, seen] += prob / 6
        active = next_mass
    assert abs(finished.total() - 1) < 2e-12
    return finished


def races():
    totals, probabilities = {}, {}
    for dwell in (7, 8, 12):
        table = stages(dwell)
        results = grow(table)
        totals[dwell] = results
        assert results[3,] + results[3, 7] == 1800
        assert results[7,] + results[7, 3] == 456
        assert results[3, 7] == (696 if dwell == 7 else 792)
        assert results[()] == 2784 and results[7, 3] == 0
        seeded = grow(table, mark_first=True)
        assert seeded[3,] + seeded[3, 7] == 360 and seeded[7,] == 96
        for label, start in (("one contact", [1 << i for i in range(6)]),
                             ("uniform", range(64))):
            stats = fluctuate(table, start)
            first3 = (stats[3,] + stats[3, 7]) / (1 - stats[()])
            assert (first3 > .5) == (label == "one contact")
            probabilities[dwell, label] = first3
    return totals, probabilities


def assembly(sevens, dwell):
    """Grow each possible minimal seven wiring one link at a time.

    A three counts only if its two members are active as a pair and
    autonomous for three consecutive updates. Changes elsewhere are allowed.
    """
    result = Counter()
    for target in sevens:
        assert len(list(autonomous_pairs(target, False))) == 1
        for order in permutations(target):
            stages = [(response_table(3, order[:k]), tuple(autonomous_pairs(order[:k], True)))
                      for k in range(1, len(order))]
            final = response_table(3, order)
            for initial in range(1, 8):
                x = initial
                completed = False
                run = {}
                for f, eligible in stages:
                    for _ in range(dwell):
                        run = {mask: run.get(mask, 0) + 1 for mask in eligible if x & mask}
                        completed |= any(t >= 3 for t in run.values())
                        x = f[x]
                transient, cycle = orbit(final, x)
                assert not transient and (len(cycle) == 7 if x else cycle == (0,))
                result[completed, bool(x)] += 1
    assert result.total() == 1260
    return result


def recruit(threes):
    """Keep every original contact. Add one new place and at least one link."""
    counts = Counter()
    for base in threes:
        for added in subsets(((0, 2), (1, 2), (2, 2))):
            if not any(i != j for i, j in added):
                continue
            f = response_table(3, base + added)
            for x, z in product((1, 2, 3), (0, 1)):
                _, cycle = orbit(f, x | (z << 2))
                counts[len(cycle)] += 1
    assert counts.total() == 72 and counts[7] == 24 and counts[3] == 0
    return counts


def period(values):
    n = len(values)
    return next(k for k in range(1, n + 1)
                if n % k == 0 and values == values[k:] + values[:k])


def follows(states, f, joint, view):
    """Does the projected group still perform its original transition?"""
    return all(f[view(x)] == view(joint[x]) for x in states)


def collide(threes, sevens):
    """Join two live cycles. Test both period and the original local dynamics."""
    finals, retained, unbroken = Counter(), Counter(), Counter()
    ports = tuple(product(range(2), range(2, 5)))
    for left, right in product(threes, sevens):
        f, g = response_table(2, left), response_table(3, right)
        internal = left + tuple((i + 2, j + 2) for i, j in right)
        for bridges in subsets(ports):
            k = len(bridges)
            joint = response_table(5, internal + bridges)
            for x, y in product(range(1, 4), range(1, 8)):
                start = x | (y << 2)
                tail, cycle = orbit(joint, start)
                for rule, view, target in ((f, lambda s: s & 3, 3), (g, lambda s: s >> 2, 7)):
                    local = tuple(view(s) for s in cycle)
                    if k:
                        assert period(local) == len(cycle)
                    else:
                        assert period(local) == target
                    if any(local) and follows(cycle, rule, joint, view):
                        assert period(local) == target
                        retained[k, target] += 1
                        if follows(tail, rule, joint, view):
                            unbroken[k, target] += 1
                finals[k, len(cycle)] += 1
    assert finals[0, 21] == retained[0, 7] == retained[0, 3] == 504
    assert finals.total() - finals[0, 21] == 31752
    assert all(retained[k, 7] == 0 for k in range(1, 7))
    assert sum(retained[k, 3] for k in range(1, 7)) == 924
    assert sum(unbroken[k, 3] for k in range(1, 7)) == 360
    assert retained[1, 3] == 312 and unbroken[1, 3] == 144
    linked = Counter()
    for (k, p), count in finals.items():
        if k:
            linked[p] += count
    assert linked[3] == 3744 and linked[7] == 3756 and linked[31] == 7056
    return linked, retained, unbroken


def witnesses():
    """Recruitment and collision examples, in left to right site order."""
    cases = (
        (((0, 0), (0, 1)), ("10", "11", "01")),
        (((0, 0), (0, 1), (1, 2)), ("100", "110", "011", "111", "001", "010", "101")),
        (((0, 0), (0, 1), (0, 2), (2, 3), (3, 4), (4, 4)),
         ("10011", "11010", "01001")),
    )
    for edges, states in cases:
        f = response_table(len(states[0]), edges)
        expected = tuple(int(s[::-1], 2) for s in states)
        assert orbit(f, expected[0]) == ((), expected)


def competition():
    """Control. Three and seven on three places

    The periods count arrangements. Two independent marks give three nonempty
    possibilities, three give seven. A minimal family closed under comparison can
    belong to a larger orbit that takes it outside itself. Let contacts be
    reciprocal. A diagonal entry says whether a place contributes directly to
    its own next response. A place can be present to itself either way.

    Try every order of the six contacts on three places. Start once, with every
    possible nonempty selection in turn. Allow seven, eight or twelve resolutions
    per addition. Count an isolated pair only after it completes a turn. Repeat
    with the seed confined to the ends of the first contact. Then allow one
    uniformly chosen contact to change in either direction after each interval.
    Carry the current marks through every edit. An observer scores encounters.
    No earlier success protects a group by decree.

    A time limit is a separate experiment. Choose each contact with probability
    p, hold the wiring fixed and allow each additional step with probability q.
    A transient m followed by a cycle r first repeats with weight q^(m+r-1).
    On three places the ratio of completed threes to sevens is
    3(1-p)[1+p+(1-p)q] / (7 p q^4). A short deadline favors early completion.
    Unrestricted edits can eventually remove every contact and silence the
    system. The sampling laws are choices for testing the idea of blind trials.
    With independent fresh attempts at fixed chance p>0, the probability
    of missing a target N times is (1−p)^N. Infinite opportunity buys nothing
    for an inaccessible target. In a single continuing world, the same
    fluctuations that open a path to closure can also destroy it. Returning,
    repairing damage and recruiting other groups are three separate tests.

    Every minimal seven in this family has a pair that would close in three
    if isolated. The pair need never have completed a turn. After ANY number
    of turns of 10 → 11 → 01 → 10, a single new reciprocal contact can give
    100 → 110 → 011 → 111 → 001 → 010 → 101 → 100.

    Finally join two already cycling groups. Keep all internal contacts. Try
    every starting position and every nonempty set of cross contacts. Keeping
    the old period and continuing the old sequence are separate observations.
    One survivor is 10|011 → 11|010 → 01|001 → 10|011. The left group continues
    undisturbed. The right group still responds but its contact back is quiet.
    """
    witnesses()
    small, large = full_cycles(2), full_cycles(3)
    assert (len(small), len(large)) == (2, 12)
    distribution, deadlines = formation_sweep()
    growth, flips = races()
    paths = {d: assembly(large, d) for d in (1, 2, 3, 4, 7)}
    newcomers = recruit(small)
    joined, retained, uninterrupted = collide(small, large)
    return dict(distribution=distribution, deadlines=deadlines, growth=growth, flips=flips,
                paths=paths, newcomers=newcomers, joined=joined, retained=retained,
                uninterrupted=uninterrupted)


def report_competition(report, result):
    growth = result["growth"][7]
    report(f"    {growth.total():,} orders and starts at seven resolutions per contact")
    report(f"    Three first {growth[3,] + growth[3, 7]:,}, later seven {growth[3, 7]:,}")
    report(f"    Seven first {growth[7,]:,}, neither {growth[()]:,}")
    report("    Under continuing edits, share reaching three first among either target")
    for start in ("one contact", "uniform"):
        report(f"      {start} start   {result['flips'][7, start]:.2%}")
    report("    Completed threes among the two periods on three places")
    for (p, q), share in result["deadlines"].items():
        report(f"      p = {p:.2f}   q = {q:.2f}   {share:.2%}")
    report("    Fixed networks, eventual periods for all nonempty starts")
    for n, counts in result["distribution"].items():
        report(f"      {n} places   three {counts[3]:,}   seven {counts[7]:,}")
    report("    Assemble only the twelve wirings known to support seven")
    report("      Steps per link    Seven first    Seven after three    Quiet")
    for dwell, paths in result["paths"].items():
        quiet = paths[False, False] + paths[True, False]
        report(f"      {dwell:>8} {paths[False, True]:>17} {paths[True, True]:>19} {quiet:>11}")
    newcomers = result["newcomers"]
    report(f"    Admit one new place to an existing pair. Seven in {newcomers[7]} of {newcomers.total()}.")
    report("    Joined groups, all 2 × 12 wirings and 3 × 7 starting positions")
    report("      Links   Original three    Uninterrupted three    Original seven")
    for k in range(1, 7):
        report(f"      {k:>3} {result['retained'][k, 3]:>16} {result['uninterrupted'][k, 3]:>21}"
               f" {result['retained'][k, 7]:>17}")
    final = result["joined"]
    report(f"    All {final.total():,} linked outcomes, grouped by final period")
    report("    " + ", ".join(f"{p} ({final[p]})" for p in sorted(final)))
    report("""
    Of the 31,752 linked outcomes the original three continues in 924 and the original
    seven in none. The seven cannot continue under a permanent link here.
    Write x' = Ax + By and y' = Dy + Bᵀx over binary marks, with A,D the isolated
    rules and B a nonzero cross contact matrix. To keep the old seven, y visits
    all seven nonzero values while Bᵀx vanishes. At rank two this forces x = 0
    and thus By = 0 throughout, which is impossible. At rank one x lies on one
    line and By on another. If the lines coincide, A sends any nonzero x off its
    line. If they differ, projecting along By leaves a one bit autonomous linear
    rule for x. On a cycle x must then be constant. Either case would require By
    to be constant on all seven values, which a nonzero B cannot do.
    The number of earlier turns makes no difference at fixed present contacts.
    """.rstrip())
