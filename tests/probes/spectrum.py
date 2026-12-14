"""
What does the knot ring at?

Spectroscopy of the saturated lump: evolve past saturation, record the winding amplitudes at the
core over a long window, remove the condensate's carrier rotation (e^{-i mu t}), FFT, and read the
discrete internal lines.

PRE STATED MEANINGS (written before looking):
  (a) three lines with ratios ~ Delta_k of the circulant fringe (0.040 : 0.580 : 2.379, i.e. 1 :
      14.4 : 59) -> the classical lump rings at the mass spectrum itself.
  (b) one line + its harmonics -> the 1D lump is a single mode oscillator, and the circulant
      spectrum lives at the MTC layer (mtc_spectrum.py), where the papers derive it.
  (c) broadband -> turbulent state. A true stationary profile is needed first.

SCOPE.  The gas sign g0 > 0 over a held uniform background
(tests/substrate/nls_soliton.py, THE SIGN).  On the committed sign the particle is the spinning lump (spinning_lump.py).

RESULT. Outcome (a) is absent: no three lines sit in the fringe ratios. The circulant spectrum is
read at the MTC layer (mtc_spectrum.py).

Usage: python3 tests/probes/spectrum.py   (~35 s)
"""

import os
import sys

import numpy as np

sys.path.insert(0, os.path.abspath(os.path.join(
    os.path.dirname(__file__), "..", "..", "interference")))
import _bootstrap  # noqa: E402,F401
from nls_soliton import _split_step, G1_OVER_G0

FRINGE = np.array([0.04034990821920736, 0.5802119201475366,
                   2.3794381716332555])          # Delta_k of the circulant


def run(report=print):
    N, L = 384, 90.0
    x = np.linspace(-L/2, L/2, N, endpoint=False)
    dx = x[1] - x[0]
    dt = 0.002
    g0, g1, rho0 = 1.0, G1_OVER_G0, 1.0
    mu = (3*g0 + 2*g1) * rho0   # hermitian condensate rate (nls_soliton BdG)
    w3 = np.exp(2j*np.pi*np.arange(3)/3)
    psi = (np.sqrt(rho0) *
           (1.0 + 0.3*w3[:, None]*np.exp(-x**2/8.0)[None, :])
           ).astype(complex)
    core = N // 2
    omega = np.exp(2j*np.pi/3)

    # reach saturation
    psi = _split_step(psi, dx, dt, g0, g1, n_steps=5000)   # t = 10

    # record window t = 10 .. 66
    every = 8
    n_rec = 3500
    ts, A1, A2 = [], [], []
    t = 10.0
    for i in range(n_rec):
        psi = _split_step(psi, dx, dt, g0, g1, n_steps=every)
        t += every*dt
        a1 = (psi[0, core] + np.conj(omega)*psi[1, core]
              + np.conj(omega)**2*psi[2, core]) / 3.0
        a2 = (psi[0, core] + np.conj(omega)**2*psi[1, core]
              + np.conj(omega)*psi[2, core]) / 3.0
        carrier = np.exp(1j*mu*t)          # remove condensate rotation
        ts.append(t)
        A1.append(a1*carrier)
        A2.append(a2*carrier)

    ts = np.array(ts)
    dts = ts[1] - ts[0]
    win = np.hanning(len(ts))

    def lines(series, n_top=6):
        S = np.fft.fftshift(np.fft.fft(np.array(series)*win))
        f = np.fft.fftshift(np.fft.fftfreq(len(ts), d=dts))*2*np.pi
        P = np.abs(S)**2
        P /= P.max()
        # top local maxima above threshold
        idx = [i for i in range(2, len(P)-2)
               if P[i] > P[i-1] and P[i] > P[i+1] and P[i] > 0.01]
        idx.sort(key=lambda i: -P[i])
        return [(float(f[i]), float(P[i])) for i in idx[:n_top]]

    d_omega = 2*np.pi/(ts[-1]-ts[0])
    report("KNOT SPECTROSCOPY: internal lines of the saturated lump")
    report("=" * 66)
    report(f"  window t = 10..{ts[-1]:.0f}, resolution "
           f"d_omega = {d_omega:.3f}")
    top = {}
    for name, series in [("a1", A1), ("a2", A2)]:
        top[name] = lines(series)
        report(f"  {name} core amplitude, dominant lines "
               f"(omega, rel. power):")
        for fr, p in top[name]:
            report(f"      omega = {fr:+7.3f}   power {p:8.3f}")
    report("-" * 66)
    report("  reference ratios: circulant fringe Delta_k = "
           f"{FRINGE[0]:.4f} : {FRINGE[1]:.4f} : {FRINGE[2]:.4f}")
    report("  (prestated meanings in the docstring. Interpret against")
    report("   (a) three line fringe / (b) single mode / (c) broadband)")

    # outcome (a): three resolved lines whose magnitudes sit in the
    # fringe ratios 1 : 14.4 : 59 (within 15 percent), in either winding
    target = FRINGE[1:] / FRINGE[0]
    fringe_found = False
    for name in top:
        mags = sorted({abs(fr) for fr, _ in top[name] if abs(fr) > d_omega})
        for i, a in enumerate(mags):
            for j in range(i + 1, len(mags)):
                for k in range(j + 1, len(mags)):
                    r = np.array([mags[j] / a, mags[k] / a])
                    if np.all(abs(r / target - 1.0) < 0.15):
                        fringe_found = True
    report(f"  outcome (a) three line fringe found: {fringe_found}")
    return {"lines": top, "d_omega": d_omega, "fringe_found": fringe_found}


if __name__ == "__main__":
    run()
