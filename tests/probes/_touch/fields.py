"""Independent field controls for interference and shape."""

from itertools import combinations, product
from math import pi, sqrt

import numpy as np


def broad_pulses():
    """Control. When overlapping disturbances add

    Adding observed group contrasts and superposing two disturbances in
    the same field are different experiments. Give a separate effective
    field signed inputs a from many directions. Over one reach their axial
    displacements range from −1 to 1. Keep the mean and directional bias P
    of the current inputs. The fraction of the remaining detail passed on
    depends on how opposite inputs agree. With angular means denoted by ⟨ ⟩,

        P = ⟨a⟩ + u ⟨ua⟩,   ⟨u²⟩ = 1
        C = ⟨a(u)a(−u)⟩ / ⟨a²⟩ (zero in silence),   answer = P + C(a−P)/2.

    The answer is nonlinear even for faint inputs. Launch two smooth pulses
    separately and together. Widen both while scaling their separation and
    observation time with them. Compare the joint reading with the sum of
    separate runs over every position and step. Broader pulses leave less
    angular detail for the nonlinear term. Exact cancellation at the middle
    alone would miss the errors elsewhere.

    Finally clear a patch of an active field. The center can recover while
    the field elsewhere still differs. Clearing the entire field leaves it
    quiet. We removed activity in these tests. The capacity to respond stayed.
    """
    shifts = np.arange(-8, 9)
    weights = np.full(len(shifts), 1/16)
    weights[[0, -1]] /= 2
    u = shifts / sqrt(weights @ shifts**2)

    def step(a):
        mean = (weights @ a)[:, None, :]
        trend = mean + u[:, None]*((weights*u) @ a)[:, None, :]
        detail = a - trend
        power = weights @ (a*a)
        pair = weights @ (a*a[:, ::-1])
        c = np.divide(pair, power, out=np.zeros_like(pair), where=power > 0)
        out = trend + .5*c[:, None, :]*detail
        for j, distance in enumerate(shifts):
            out[:, j] = np.roll(out[:, j], distance, axis=-1)
        return out, (weights @ (detail**2)).sum(axis=1), power.sum(axis=1)

    errors, residuals = [], []
    for width in (12, 24, 48, 96):
        x = np.arange(-40*width, 40*width)/8
        left = np.maximum(0, 1 - (2*(x+width)/width)**2)**4
        right = np.roll(left[::-1], 1)
        starts = np.stack([left, right, left+right, left-right])
        a = np.repeat(starts[:, None, :], len(u), axis=1)
        error = reference = detail = total = 0.
        for _ in range(7*width//2 + 1):
            first, second, both, opposite = weights @ a
            assert abs(opposite[len(x)//2]) < 1e-11
            error += ((both-first-second)**2).sum()
            reference += ((first+second)**2).sum()
            a, remainder, power = step(a)
            detail += remainder[2]
            total += power[2]
        errors.append(sqrt(error/reference))
        residuals.append(sqrt(detail/total))
    assert .03 < errors[0] < .04 and .008 < errors[-1] < .01
    assert max(np.diff(errors)) < 0 and max(np.diff(residuals)) < 0
    field = np.ones((3, len(u), 768))
    field[1, :, 368:400] = 0
    field[2] = 0
    for _ in range(40):
        field, _, _ = step(field)
    intact, cleared, blank = weights @ field
    local = abs(intact[384] - cleared[384])
    elsewhere = max(abs(intact-cleared))
    assert not blank.any() and local < .01 < elsewhere
    return tuple(errors), float(local), float(elsewhere)


def collective_balance():
    """Control. A whole group reproduces its members while adding up to silence

    Give a real profile x the answer Q(x) = x² − mean(x²). Consider n equal
    patches. Let one read (n−1)/(n−2) and the others −1/(n−2). Take turns
    choosing which patch stands out. Each profile is a fixed answer, and
    their sum vanishes. The sum of all the others is therefore −x. The group
    reproduces the missing member because Q(−x) = Q(x) = x. This works at
    every n ≥ 3. No order of events is needed for this calculation.

    Why does comparing just two yield three? For a real quadratic
    response Q(x)=B(x,x) with ⟨u,B(v,w)⟩ fully symmetric, suppose each profile
    in a closed list reproduces itself and consecutive x,y give z=Q(x+y).
    Expanding the square gives ⟨y,z⟩=‖y‖²+3⟨x,y⟩ and similarly for x.
    Summing around the list gives the same total overlap at lags one and two,
    each equal to minus half the sum of squared sizes. Hence Σ‖x+y+z‖²=0.
    Consecutive triples give x+y+z=y+z+w=0, so w=x. Here reciprocity holds
    on zero mean profiles. Larger groups escape the pair requirement.
    """
    for n in range(3, 13):
        # Each row is (n−2) times the profile. Keep every check integral.
        rows = n*np.eye(n, dtype=int) - 1
        assert not rows.sum(axis=0).any()

        def fixed_answer(inputs, expected):
            squares = inputs**2
            return np.array_equal(n*squares - squares.sum(axis=-1, keepdims=True),
                                  n*(n-2)*expected)

        assert fixed_answer(rows, rows) and fixed_answer(-rows, rows)
        for i, j in combinations(range(n), 2):
            assert any(fixed_answer(rows[i]+rows[j], row) for row in rows) == (n == 3)


def snapshot():
    """Control. A turn as an internal clock or as a change of position

    As a control, give the emergent medium one real periodic profile f. Let its current
    square act through the spatial weights √6 [cos(s-t) + cos(2(s-t))].
    These weights select two harmonics. They are extra structure. For these
    profiles the phase that predicts the next displacement can be read from
    two ordinary measurements of a single snapshot. At a quarter period they
    are mean(f³)/6 and mean((f(s+π/2)-f(s))³)/24. Mirroring f preserves every
    two point autocorrelation but reverses the second reading and the shift.

    Write c₁,c₂ for the two positive Fourier coefficients. Translating
    the origin changes each angle but leaves δ = arg(c₂) − 2 arg(c₁)
    unchanged. Squaring makes the next coefficients proportional to
    conjugate(c₁)c₂ and c₁², respectively. Hence δ becomes −2δ. Keeping
    the shape requires 3δ = 0 modulo 2π. This gives the two nonzero angles
    tested below. The angle of the first coefficient advances by δ while
    the relative shape angle stays fixed.

    Now change the earlier fixed profile condition. Let a contribution
    supply its own partner instead of requiring Q(x)=x. Write
    y = Q(x), z = Q(y), Q(x) = B(x,x). Ask for Q(x+y) = x throughout a
    closed chain. This is a compatibility test on profiles. Only Q(x)
    enters the update. On this subspace ⟨u,B(v,w)⟩ is symmetric in all
    three entries because it is proportional to the average of uvw.
    Expanding 2B(x,y) = x−y−z and taking products with x and y gives

        H(x,y) = ‖y‖² − 5‖x‖² + 3⟨x,y⟩
        H(y,z) − H(x,y) = ‖x+y+z‖².

    On a closed chain these increases sum to zero. Every triple sums to
    zero, so consecutive triples give the same first and fourth member.
    This argument needs reciprocity and recovery. It gives neither a
    first fluctuation nor a reason to keep previous profiles in a region.

    Align successive profiles and the apparent cycle disappears. A translation
    can imitate an internal clock. Also, opposite changes to one hidden harmonic
    are erased in one answer while a nearby change of shape grows. Return,
    memory of a particular event, and repair of damage need separate tests.
    """
    angles = []
    for n, offset in product((96, 192, 384), (0, .5)):
        s = 2*pi*(np.arange(n)+offset)/n
        delta = s[:, None] - s
        weights = sqrt(6)*(np.cos(delta) + np.cos(2*delta))/n

        def profile(delta):
            return 2/sqrt(3)*np.cos(s) + sqrt(2/3)*np.cos(2*s + delta)

        def respond(f):
            return weights @ (f*f)

        def rms(f):
            return np.sqrt(np.mean(f*f))

        def first(f):
            return np.mean(f*np.exp(-1j*s))

        mirrored = []
        for sign in (1, -1):
            f = profile(sign*2*pi/3)
            rise = np.roll(f, -n//4) - f
            angle = np.angle(np.mean(f**3)/6 + 1j*np.mean(rise**3)/24)
            g = respond(f)
            measured = np.angle(first(g)*first(f).conjugate())
            assert abs(measured - angle) < 1e-12
            assert rms(g - np.roll(f, -sign*n//3)) < 1e-12
            h = respond(g)
            assert rms(respond(h) - f) < 1e-12
            assert rms(f+g+h) < 1e-12
            for x, y in ((f, g), (g, h), (h, f)):
                assert rms(respond(x+y) - x) < 1e-12
            mirrored.append(np.abs(np.fft.fft(f))**2)
            hidden = 0.1*sqrt(2)*np.cos(6*s)
            assert rms(respond(f + hidden) - respond(f - hidden)) < 1e-12
            disturbed = profile(sign*2*pi/3 + .001)
            initial = rms(disturbed - f)
            for _ in range(9):
                disturbed = respond(disturbed)
            assert rms(disturbed - f) > 100*initial
            angles.append(round(float(np.degrees(angle))))
        np.testing.assert_allclose(*mirrored, rtol=1e-12, atol=1e-12)
    assert angles == [120, -120]*6
    return tuple(angles[:2])


def phase_window():
    """Control. How much of a region a phase measurement needs

    Fit the two known wavelengths in 64 readings with a free constant and
    noise of standard deviation 0.01. Vary the origin and shape across
    2,048 trials. An individual place can contribute to a reading that it
    cannot reliably determine. The window sizes depend on the probe and noise.
    """
    rng = np.random.default_rng(612)
    origin, delta = rng.uniform(-pi, pi, (2, 2048, 1))
    noise = .01*rng.standard_normal((2048, 64))
    errors = []
    for width in (1, .5, .25, .125):
        t = 2*pi*width*((np.arange(64)+.5)/64-.5)
        design = np.column_stack([np.ones_like(t), np.cos(t), np.sin(t),
                                  np.cos(2*t), np.sin(2*t)])
        s = origin + t
        f = 2/sqrt(3)*np.cos(s) + sqrt(2/3)*np.cos(2*s+delta)
        _, a, b, c, d = ((f+noise) @ np.linalg.pinv(design).T).T
        relative = (c-1j*d)*(a+1j*b)**2 * np.exp(-1j*delta[:, 0])
        errors.append(float(np.median(abs(np.degrees(np.angle(relative))))))
    assert errors[0] < 1 and min(np.diff(errors)) > 0 and errors[-1] > 60
    return tuple(errors)


def spatial_returns():
    """Control. A second check on the difference between geometry and timing

    In a plane, keep one wavelength of a real field after squaring. At each
    active vector there is at most one unordered pair of vectors of that
    length adding to it. In a triangle p+q+r=0 each output coefficient is
    twice the conjugate product of the other two. For a rigid translation
    the three shift factors must therefore have the same angle. Their
    product is one. This counts alignments even without a time law.

    In three dimensions two triangles can share a vector. Multiple pairs
    can now feed it. Retain the shortest vectors of an oblique reciprocal
    lattice and evaluate the square by convolution. A second triangle allows
    six steps under this rule. It fails the joint recovery test above.
    """
    periods = []
    for dim in (2, 3):
        vectors = []
        third = (0,) if dim == 2 else (-1, 0, 1)
        for i, j, k in product(range(-2, 3), range(-1, 2), third):
            if (2*i-j-k)**2 + 3*(j*j+k*k) == 4:
                vectors.append((i, j, k))
        assert len(vectors) == (6 if dim == 2 else 10)
        z = np.exp(2j*pi/3)
        scale = 1 if dim == 2 else sqrt(2)
        coeffs = {(1, 0, 0): .5, (0, 1, 0): scale/2, (1, 1, 0): scale*z/2,
                  (0, 0, 1): .5, (1, 0, 1): -z/2}
        coeffs.update({tuple(-x for x in p): np.conj(c) for p, c in list(coeffs.items())})
        start = np.array([coeffs[p] for p in vectors])
        factors = np.exp(1j*pi/3*(np.array(vectors) @ [2, 2, -1]))
        sums = np.array(vectors)[:, None, :] + np.array(vectors)
        pairs = np.array([(sums == p).all(axis=2) for p in vectors])

        def square(c):
            return np.einsum("ijk,j,k->i", pairs, c, c)

        assert bool(max(abs(square(start + square(start))-start)) < 1e-11) == (dim == 2)
        current = start
        for t in range(1, 7):
            current = square(current)
            assert max(abs(current-start*factors**t)) < 1e-11
            if max(abs(current-start)) < 1e-11:
                periods.append(t)
                break
    assert periods == [3, 6]
    return tuple(periods)
