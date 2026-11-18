"""The mass echoes, read from the closure step each generation adds.

THE QUESTION. The up quark readings carry one echo per generation: m_u = (4 + h10) m_e, m_c = (12 + delta) m_mu,
m_t = (97 + 1/2K) m_tau (words.py, masses.py). The echo menu of the grammar holds six
entries (edge_grammar.py), and the data resolve the word count, not the echo (closure_search.py).
Which echo does each generation's own closure step carry?

PREMISES. P1 the generation words of words.py: the seed pair ff, the step letter a forced by the
neutral lane, and the terminus f^4 + a^4 at the completed simple current orbit, J^3 = 1. P2 the
SU(3)_3 weights h = C2/K with K = 6, and fusion from the S matrix (Verlinde). P3 the
vacuum to centre amplitude sum, P = sum of |S_0J|^2 over the simple
currents = |Z3|/D^2, 2 pi times the topological coupling of the
Octavian Coherence Gate paper (computed in wiring.py), the same P the engine reads for alpha_G2(M_Pl).

STATEMENTS (the numbers below check each one).
  E1 (the seed). The seed is the generation's first closure. Its zero point is the weight of the
     fundamental primary, h10 = 2/9, the same for the up arm ff and the down arm aa. The seed vertex
     f x f -> fbar reads the same number, 2 h10 - h(0,1) = h10, because a weight and its conjugate
     are equal.
  E2 (the step). The step adds the one dimensional intertwiner f x fbar -> a (words.py). Its weight
     gap is h11 - 2 h10 = 1/18 = delta.
  E3 (the terminus). The terminus adds no vertex. It completes the simple current orbit, and it
     carries that orbit's vacuum to centre sum, P = 3/36 = 1/12 = 1/2K.
  E4 (the zero point is universal). The data confirm it. Read per word instead, the down seed's own
     vertex a x a = (0,0) + (0,3) + (1,1) + (3,0) gives a gap of 1, 0, 1/2 or 0. The light quark
     ratios carry no scale (bottom_coordinate.py B5). On m_s/m_ud every per word reading misses by
     more than five standard deviations, and the universal h10 lands at +0.2. This is the one
     contact with data.

RESULT. Each generation's echo is the share its closure step carries. The seed carries the zero
point of the fundamental primary, the step carries the gap of its vertex, and the completed orbit
carries its vacuum to centre sum. With no measured mass this gives h10, delta and 1/2K, one echo per generation,
and the other entries of the echo menu do not arise. The data confirm that the zero
point is universal: every reading of the down seed's own vertex fails m_s/m_ud.

Usage: python3 tests/probes/echo_ladder.py     (a few seconds)
"""

import contextlib
import io
import math
import os
import sys
from fractions import Fraction

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import _bootstrap  # noqa: E402,F401
from interference import masses, wiring, words  # noqa: E402
from interference import root as r  # noqa: E402
from interference.reference import PDG_LIGHT_RATIOS  # noqa: E402

LEVEL = 3
K = LEVEL + 3
PRIMARIES = [(a, b) for a in range(LEVEL + 1) for b in range(LEVEL + 1) if a + b <= LEVEL]
F, FB, A = (1, 0), (0, 1), (1, 1)
POINTED = ((0, 0), (3, 0), (0, 3))


def weight(p):
    """Sugawara weight h = C2/K of an SU(3)_3 primary."""
    a, b = p
    return Fraction(a * a + b * b + a * b + 3 * a + 3 * b, 3) / K


def _orbit(v):
    """Weyl orbit of a shifted weight, with signs."""
    seen, stack = {}, [(v, 1)]
    while stack:
        u, s = stack.pop()
        if u in seen:
            continue
        seen[u] = s
        stack += [((-u[0], u[0] + u[1]), -s), ((u[0] + u[1], -u[1]), -s)]
    return seen.items()


def s_matrix():
    """The SU(3)_3 S matrix, normalised with S_00 > 0."""
    ip = lambda x, y: (2 * x[0] * y[0] + x[0] * y[1] + x[1] * y[0] + 2 * x[1] * y[1]) / 3
    S = np.array([[sum(s * np.exp(-2j * np.pi * ip(u, (m[0] + 1, m[1] + 1)) / K)
                       for u, s in _orbit((l[0] + 1, l[1] + 1))) for m in PRIMARIES] for l in PRIMARIES])
    S = S / math.sqrt(np.real(S @ S.conj().T)[0, 0])
    return S * np.sign(np.real(S[0, 0]))


def fusion(S, a, b):
    """The channels of a x b, by Verlinde."""
    i0, ia, ib = PRIMARIES.index((0, 0)), PRIMARIES.index(a), PRIMARIES.index(b)
    out = []
    for c in PRIMARIES:
        ic = PRIMARIES.index(c)
        n = sum(S[ia, m] * S[ib, m] * np.conj(S[ic, m]) / S[i0, m] for m in range(len(PRIMARIES)))
        if round(float(np.real(n))) > 0:
            out.append(c)
    return out


def ladder(S):
    """E1 to E3: the echo each generation's closure step carries."""
    gen1 = weight(F)                                   # zero point of the fundamental primary
    assert FB in fusion(S, F, F) and 2 * weight(F) - weight(FB) == gen1
    assert A in fusion(S, F, FB)
    gen2 = weight(A) - weight(F) - weight(FB)
    d = wiring.su3_qdims(LEVEL)
    D2 = sum(v * v for v in d.values())
    gen3 = Fraction(round(sum(d[p] ** 2 for p in POINTED)), round(D2))
    return gen1, gen2, gen3


def light_ratios(m_u, m_d, m_s):
    m_ud = (m_u + m_d) / 2
    q = math.sqrt((m_s ** 2 - m_ud ** 2) / (m_d ** 2 - m_u ** 2))
    return m_u / m_d, m_s / m_ud, q


def run(report=print):
    S = s_matrix()
    e1, e2, e3 = ladder(S)
    assert (e1, e2, e3) == (r.h10, r.delta, Fraction(1, 2 * K))
    report(f"E1 seed: zero point of the fundamental primary {e1} = h10. The seed vertex f x f -> fbar reads the same.")
    report(f"E2 step vertex f x fbar -> a: gap {e2} = delta.")
    report(f"E3 terminus: vacuum to centre sum of the simple current orbit {e3} = 1/2K.")

    base_u, _, _, base_d = words.walk_bases()
    with contextlib.redirect_stdout(io.StringIO()):
        m = masses.derive(r.derive())
    m_e, m_s = r.M_E_ANCHOR_MEV, m["m_s"]
    m_u = (base_u + float(e1)) * m_e
    assert abs(m_u / m["m_u"] - 1) < 1e-9
    aa = fusion(S, A, A)
    assert aa == [(0, 0), (0, 3), (1, 1), (3, 0)]
    readings = {"universal": float(r.h10)}
    readings.update({f"word {c}": float(abs(weight(c) - 2 * weight(A))) for c in aa})
    ref = PDG_LIGHT_RATIOS["ms_over_mud"]
    pulls = {}
    for name, echo in readings.items():
        _, smud, _ = light_ratios(m_u, (base_d + echo) * m_e, m_s)
        pulls[name] = (smud - ref[0]) / ref[1]
        report(f"E4 {name:16s} echo {echo:.4f}: m_s/m_ud {smud:.3f} ({pulls[name]:+.1f} sigma)")
    assert abs(pulls["universal"]) < 1
    assert all(abs(p) > 5 for k, p in pulls.items() if k != "universal")
    report("RESULT: one echo per generation from its closure step, h10, delta, 1/2K. "
           "The zero point is universal: every per word reading of the down seed fails m_s/m_ud.")
    return dict(echoes=(e1, e2, e3), pulls=pulls)


if __name__ == "__main__":
    run()
