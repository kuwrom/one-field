"""The wave read from the live contact network, and its controls."""

from itertools import product
from math import cos, pi, sqrt

import numpy as np

from .network import answer, branching_network, uniform


def source_step(roots, edge):
    """Exact symmetry reduction, with one outward representative per root."""
    n = len(roots)
    new = tuple(roots[j - 1] ^ roots[(j + 1) % n] ^ edge[j] for j in range(n))
    return new, roots


def contrast(x, y):
    """One simultaneous measurement of two adjoining groups."""
    a, b, c = x * (1 - y), x * y, (1 - x) * y
    return complex(a - (b + c) / 2, sqrt(3) * (b - c) / 2)


def wave_controls():
    # The open control has the same valence at every interior site.
    graph, levels = branching_network(0, 9)
    current = {0, 1}
    for t in range(len(levels)):
        for d, groups in enumerate(levels):
            assert all(uniform(g, current) == int(d <= t) for g in groups)
        current = answer(graph, current)
    graph, levels = branching_network(3, 8)
    quiet = set()
    assert answer(graph, quiet) == quiet
    current = {0, 1, 2}
    for t in range(9):
        assert all(uniform(g, current) == int(t % 2 == 0) for g in levels[0])
        current = answer(graph, current)

    # An even number of contacts per place gives no cycle of the window.
    for degree, expected in ((4, "ABBAAAAB"), (6, "ABBAA")):
        graph, levels = branching_network(3, len(expected), degree)
        current, trace = {0, 1}, ""
        for _ in expected:
            pair = tuple(int(g[0] | g[1] <= current) for g in levels[:2])
            trace += {(1, 0): "A", (1, 1): "B", (0, 1): "C"}[pair]
            current = answer(graph, current)
        assert trace == expected

    # Six cycle with two initial edges, no triangle anywhere.
    graph, levels = branching_network(6, 8)
    current = {0, 1, 3, 4}
    for t in range(9):
        for d, groups in enumerate(levels):
            for i, g in enumerate(groups):
                expected = i % 3 != 2 and t >= d and (t - d) % 3 != 2
                assert uniform(g, current) == int(expected)
        current = answer(graph, current)


def polygons():
    # Compare the reduction with the full graph for every initial root mask.
    for n in range(3, 9):
        graph, levels = branching_network(n, 6)
        for mask in product((0, 1), repeat=n):
            current = {j for j, active in enumerate(mask) if active}
            roots, edge = mask, (0,) * n
            for _ in range(7):
                assert roots == tuple(uniform(g, current) for g in levels[0])
                assert edge == tuple(uniform(g, current) for g in levels[1])
                roots, edge = source_step(roots, edge)
                current = answer(graph, current)

    # For one marked edge the source and its adjacent shell return at n.
    for n in range(3, 65):
        start = ((1, 1) + (0,) * (n - 2), (0,) * n)
        roots, edge = start
        for t in range(1, n + 1):
            roots, edge = source_step(roots, edge)
            result = [0] * n
            for j in range(-t, t + 2):
                result[j % n] ^= 1
            assert roots == tuple(result)
            assert ((roots, edge) == start) == (t == n)


def readout():
    # Vary all simultaneous populations of a group of 60 observations.
    count = 0
    for a in range(61):
        for b in range(61 - a):
            for c in range(61 - a - b):
                z = (a * contrast(1, 0) + b * contrast(1, 1) + c * contrast(0, 1)) / 60
                amplitude2 = ((a - b)**2 + (b - c)**2 + (c - a)**2) / (2 * 60**2)
                assert abs(abs(z)**2 - amplitude2) < 1e-12
                occupancy = (a + b + c) / 60
                projected = (z * np.exp(-1j * pi / 3)).real
                assert abs((a + b) / 60 - 2 * (occupancy + projected) / 3) < 1e-12
                count += 1
    assert contrast(1, 0) + contrast(1, 1) + contrast(0, 1) == contrast(0, 0) == 0
    assert abs(abs(contrast(1, 0) + contrast(1, 1)) / 2 - 0.5) < 1e-12
    return count


def wave():
    """T5  What the phase tracks

    Look along the responding branches at six fixed groups, numbered 0 through 5. Each
    column below tracks the same group at every step. A 1 means it currently
    contributes. A 0 means it is quiet. Read down column 2 as the first pulse
    passes. Read across the rows to follow the pulse. The graph stays fixed.
    Only the current pattern of participation changes. This example tracks a
    wave front, not a bound particle.

    Cancellation at each parent leaves u(d+1,t+1) = u(d,t) on either responding
    branch. Distance d counts contacts. Time t counts joint resolutions. From the
    repeating core reading 1,1,0 we get, after arrival,

        u(d,t) = (2/3)[1 + cos(2π(t-d)/3 - π/3)].

    This is a travelling wave on the samples. It obeys the discrete wave equation
    by translation. The continuous curve between samples is an interpolation.
    The individual place has just its live response. The present ring reveals the
    preceding core in this solution. There is no archive, though information can
    persist in the current arrangement. A complete orbit identifies its predecessor.

    The comparison supplies the three. With one edge initially marked on an
    n-gon, at resolution t the active corners are the integers from -t to t+1
    reduced modulo n, canceling repeats in pairs. The two shifts by one supply
    the ends, and the outward neighbors supply the missing interior. The first
    silence of the corners is at t = n-1, when each occurs twice. At n the
    original edge returns with a quiet ring. Changing the polygon changes the
    period. Two opposite seeds on a hexagon also realize three. With four or six
    contacts per place the window reads A, B, B, A and does not cycle. This is why the
    minimal comparison proof and a particular network realizing it are separate.

    Measure adjoining shells in ONE current arrangement. For fractions a,b,c of
    equally weighted windows reading A,B,C, with quiet windows in the denominator,

        Z = a - (b+c)/2 + i √3 (b-c)/2
        |Z|² = [(a-b)² + (b-c)² + (c-a)²]/2.

    A rotation representing the cycle must return in three turns of the rule.
    Fix A as reference and choose one orientation. Phase is the direction of
    this imbalance. Amplitude is its magnitude. Three neighboring windows can
    all be cycling and have the same zero contrast as an untouched group. Their
    occupancy a+b+c distinguishes the two cases. At zero contrast no angle is
    defined. The core fraction a+b has cosine amplitude 2|Z|/3 for a group
    advancing together at fixed occupancy.

    The interference term appears upon measuring the group. Squaring the size
    of Z1+Z2 adds 2 Re(conj(Z1) Z2) to the two separate intensities. At a single
    site identical parity inputs cancel, whereas two independently measured,
    aligned group readings add. This establishes a meaning of interference in
    the reading. The control on overlapping disturbances adds two in one field.
    """
    errors, frames = {}, []
    for degree, depth in ((3, 13), (5, 7), (7, 5)):
        graph, levels = branching_network(3, depth, degree)
        assert all(len(ns) == degree for ns in graph if len(ns) > 1)
        worst = 0
        for i, j, k in ((0, 1, 2), (1, 2, 0), (2, 0, 1)):
            current = {i, j}
            shells = [g[i] | g[j] for g in levels]
            previous = None
            for t in range(depth + 1):
                marks = [uniform(g, current) for g in shells]
                if degree == 3 and i == 0 and 1 <= t <= 4:
                    frames.append(tuple(marks[:6]))
                assert all(g[k].isdisjoint(current) for g in levels)
                if previous is not None:
                    assert marks[1:] == previous[:-1]
                previous = marks  # observer only
                readings = [contrast(x, y) for x, y in zip(marks, marks[1:])]
                for d, z in enumerate(readings):
                    theta = 2*pi*(t-d)/3
                    expected = np.exp(1j*theta) if t >= d else 0j
                    mark = 2*(1 + cos(theta - pi/3))/3 if t >= d else 0
                    worst = max(worst, abs(z - expected), abs(marks[d] - mark))
                for d in range(min(t - 1, len(readings) - 2)):
                    triple = readings[d:d + 3]
                    assert all(abs(z) > .99 for z in triple) and abs(sum(triple)) < 1e-12
                current = answer(graph, current)
        assert worst < 1e-12
        errors[degree] = worst
    for x, y in product((contrast(1, 0), contrast(1, 1), contrast(0, 1)), repeat=2):
        assert abs(abs(x+y)**2 - abs(x)**2 - abs(y)**2 - 2*(x.conjugate()*y).real) < 1e-12
    wave_controls()
    polygons()
    assert tuple(row[2] for row in frames) == (0, 1, 1, 0)
    return errors, readout(), tuple(frames)
