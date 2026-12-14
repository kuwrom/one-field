"""A conditional lower bound on substrate depth from proton stability.

SCOPE.  The depth rho xi^3 is the coherent amplitude sharing one healing cell.  The coupling
ratio g_1/g_0 = 1/sqrt(2) on the gas sign fixes the shape of the self-interference
(nls_soliton.py).  Its strength depends on the depth.

THE BOUND.  The web predicts a stable proton because no edge changes a knot's species
(root.EchoTerm).  This probe asks what proton stability would require of a proposed
unwinding mechanism.  A knot can unwind through a node event that leaves the fixed norm
manifold (knot_charge.py).  Suppose such an event produces the decay channel tested by
Super-K with probability exp(-c rho xi^3) per attempt (confined_phase.py).  The action
coefficient c is positive and unknown.  Taking one attempt per Planck time gives a partial
lifetime tau = t_Pl exp(c rho xi^3).  The framework obtains t_Pl from M_Pl through the
m_e anchor and takes the healing time to be Planckian (root.py, C_EFF).

The Super-K partial lifetime limit used here, tau > tau_p = 1.6e34 yr, then gives

    c rho xi^3  >  ln(tau_p / t_Pl)  ≈  196.

The lower bound on rho xi^3 scales as 1/c.  For c of order unity it requires rho xi^3 >> 1.
A derivation forcing rho xi^3 ~ 1 would rule out this reading.  No prediction uses the
height above the bound.

The separate ensemble estimate requires fewer than one expected unwinding among ~1e80
baryons over a Hubble time.  That condition gives c rho xi^3 > ln(N t_H / t_Pl) ≈ 324.

THE CHANNEL.  The node event unwinds a pi_3 texture of the populated relative sector in
the gas sign probes (knot_charge.py, effective_action.py).  The self-bound clock lump carries
no such texture (knot_in_lump.py).  Its closed circulation persists by conservation of charge
and angular momentum (spinning_lump.py).  The bound therefore does not apply directly to it.

If the common mode carries the gauge coupling alpha_G2, it fixes rho xi^3 at 3 in the range
convention and 8.49 in the 1/(4|mu0|) convention (substrate_coupling.py, channel_response.py
X3-X5).  The proton bound would then require c above about 65 and 23 respectively.  Both
values conflict with the node event reading for c of order unity.

STANDING OF THE PHYSICAL LAYER.  Depth: a lower bound under the node event reading, with its kill.
Winding protection: derived given the gap (the stabilizing Faddeev-Skyrme quartic is constructive, effective_action.py,
and the gap is measured, knot_spectrum.py). Lorentz symmetry: the carrier's
symmetry in the empty field
(relativistic_carrier.py, lump_in_empty_field.py).  Locked clocks: a prediction with a stated kill.
The realization program's falsifiers are in PREDICTIONS (dark matter nulls, Bell, EP).  Every entry
is a derivation, a measurement, or a prediction with its kill.

PROGRAM (the strength reading, within the program that verifies the gauge fields as substrate excitations):
the algebra already fixes an inherent Planck scale interference strength,
alpha_G2(M_Pl) = 1/(24 pi) (root.py, topological bootstrap).  If the gauge sector is derived as
substrate excitations, that coupling becomes a function of substrate parameters, and 1/(24 pi)
inverts into a DERIVED depth. The medium's interference weight would then be inherent to the minimal form.
The only contingent inputs left would be existence itself and the names of units.

Usage: python3 tests/probes/substrate_depth.py
"""

import math
import os
import sys

_here = os.path.dirname(os.path.abspath(__file__))
for p in (os.path.dirname(_here),
          os.path.join(os.path.dirname(os.path.dirname(_here)),
                       "interference"),
          os.path.join(_here, "interference")):
    if p not in sys.path:
        sys.path.insert(0, p)
import _bootstrap  # noqa: E402,F401

# Observational constants are centralized in interference/reference.py.
from root import SUPER_K

TAU_P_YR = SUPER_K['tau_p_yr']       # Super-K partial lifetime bound
YR_S = SUPER_K['yr_s']               # Julian year, s
N_BARYON = SUPER_K['N_baryon']       # baryons in the observable universe
T_HUBBLE_S = SUPER_K['t_Hubble_s']   # ~13.8 Gyr


def run(report=print):
    from root import M_Pl_GeV, HBAR_SI, GEV_PER_J

    report("SUBSTRATE DEPTH: lower bound under the node event reading")
    report("=" * 66)
    # Planck time from the framework's own derived M_Pl (m_e anchor)
    E_Pl_J = M_Pl_GeV / GEV_PER_J
    t_Pl = HBAR_SI / E_Pl_J
    assert 5.0e-44 < t_Pl < 5.8e-44
    tau_p = TAU_P_YR * YR_S
    per_proton = math.log(tau_p / t_Pl)
    ensemble = math.log(N_BARYON * T_HUBBLE_S / t_Pl)
    report(f"  attempt clock: t_Pl = hbar/M_Pl = {t_Pl:.3e} s "
           f"(M_Pl derived from the m_e anchor)")
    report(f"  Super-K partial lifetime limit used here: {TAU_P_YR:.1e} yr")
    report("  With one attempt per t_Pl and probability exp(-c rho xi^3),")
    report(f"    c rho xi^3 > ln(tau_p/t_Pl) = {per_proton:.1f}.")
    report("  Separately, fewer than one expected unwinding among ~1e80 baryons")
    report(f"  over a Hubble time requires c rho xi^3 > {ensemble:.1f}.")
    assert 190.0 < per_proton < 200.0
    assert 315.0 < ensemble < 330.0
    report("-" * 66)
    report("  The lower bound on rho xi^3 scales as 1/c.")
    report("  For c of order unity, rho xi^3 ~ 1 would rule out this reading.")
    report("  The self-bound clock carries no such winding (THE CHANNEL).")
    return dict(t_Pl=t_Pl, per_proton=per_proton, ensemble=ensemble)


if __name__ == "__main__":
    run()
