# one-field

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.20323890.svg)](https://doi.org/10.5281/zenodo.20323890)
[![tests](https://github.com/kuwrom/one-field/actions/workflows/tests.yml/badge.svg)](https://github.com/kuwrom/one-field/actions/workflows/tests.yml)

Anything that exists already affects itself by being there. To be is, minimally, to be self-present. We mean this physically. A field has access to itself, the way a single photon passing through both slits interferes with itself. We call this self-presence, and interference is how it shows up. This framework starts from one field touching itself and records what emerges.

**A substrate self-interferes. Exactly one family of standing wave patterns closes to give our universe: the Standard Model, gravity, and the dark sector.**

Concretely, the code starts from one dimensionful anchor (the electron mass) and the closure demand, whose unique solution becomes visible at depth three as one algebra. From these it produces the other eight fermion masses, the CKM and PMNS scorecards, the electroweak scale, the fine structure and strong couplings, Newton's constant, and the dark matter fraction. It has no free parameters. Every rule that fixes the structure states one of the framework's premises, so there are no structural choices either ([`gate_set.py`](tests/audit/gate_set.py)). The framework has no Lagrangian.

## How to read this

This is an audit. Wherever a choice could be made, the code lists every option, shows why each one fails, and keeps the one that is left.

Think of it as watching an interference pattern form. Numbers appear, and we identify the pattern by comparing its numbers with measured values. That is why each result is called an identification. Before that comparison, every alternative on its list has already been ruled out.

A pattern is affected by its own state, and we call that effect backreaction. In the engine each reading is a base plus the echoes of its resolved state through the channels that bind it, solved as one fixed point, `x = b + W(x)`. The number of echo rounds a result includes is its depth. A textbook would describe this as dressing a bare value. Here there is no bare value. Each result already includes its backreaction at that depth, so it is one number, not one that changes with the energy scale. We call that number its reading.

The octonions locate the structure, and they can follow only three rounds of backreaction. Deeper rounds are computed by the recursive web. Separately, simulations of the field check that the same structure forms on its own.

Measured values enter in two places. The electron mass sets the unit, and experimental data is used for comparison. Some measurements are quoted in a convention, such as `M_W` and `M_Z` in MS-bar or `α_s` at `M_Z`. There, standard published formulas translate our number into that convention ([`test_blindness.py`](tests/audit/test_blindness.py)). The measured Higgs mass enters only in those formulas. None of the derivation depends on them.

## Run it

```bash
git clone https://github.com/kuwrom/one-field.git
cd one-field
pip install -r requirements.txt
python3 interference/run.py   # full derivation, prints scorecard and derivation graph
pytest -q                     # 303 fast tests (pytest -m slow runs the 18 slow ones, 321 in all)
```

Python 3.10+, NumPy, SciPy. The tests add pytest, SymPy and python-flint (all in `requirements.txt`). The runner takes under a minute on one core, the fast tests a few minutes.

## Masses (one anchor in, eight out, max error 0.4%)

| Particle |     Predicted |           PDG |       Error |   Pull | Method                         |
| -------: | ------------: | ------------: | ----------: | -----: | :----------------------------- |
|        e | 0.5109990 MeV | 0.5109990 MeV |      anchor |        | CODATA, sole dimensional input |
|        μ |  105.6584 MeV |  105.6584 MeV | +0.0000003% | +0.12σ | Brannen Z₃ (predicted)         |
|        τ |  1776.909 MeV |  1776.930 MeV |    −0.0012% | −0.23σ | Brannen Z₃ (predicted)         |
|        u |     2.158 MeV |      2.16 MeV |       −0.1% | −0.06σ | (38/9) m_e                     |
|        d |     4.713 MeV |      4.70 MeV |       +0.3% | +0.29σ | (83/9) m_e                     |
|        s |      93.8 MeV |      93.5 MeV |       +0.4% | +0.70σ | Q = 2/3 + (2/9)/6³ + bridge    |
|        c |    1273.8 MeV |      1273 MeV |      +0.06% | +0.28σ | (217/18) m_μ                   |
|        b |    4193.8 MeV |      4183 MeV |       +0.3% | +2.54σ | Q = 2/3 + (1/2)/6³             |
|        t |    172.51 GeV |    172.57 GeV |     −0.036% | −0.21σ | (1165/12) m_τ                  |

**Fine print: mass coordinates and what identified means**

**Identified.** A mathematical object observed as a physical one, with the exhaustion of its committed menu (the finite list of candidates, fixed in code before any comparison with data) and the reason no other lane closes, separately falsifiable. Its theorems are executable in this repo.

**Pulls.** The residual over the PDG 2024 standard deviation. For u, d, s, c and b the PDG quotes a 90% confidence band, read here as 1.645 standard deviations. The bottom quark is the tightest test: +2.5σ from the PDG average and −0.4σ from the FLAG Nf = 2+1+1 lattice average ([`bottom_coordinate.py`](tests/probes/bottom_coordinate.py)).

The framework produces one completed reading per fermion, with the backreaction of its channels included: the EM channel to depth 4 for the leptons, the WZW channel at depth 1 for the quarks. It does not run to a scale, so each comparison names the coordinate of the external reference. Leptons are compared at the propagator pole, and the top at the PDG direct mass reference. Confined heavy quarks (c, b) are compared at the self-scale `m(m)`. Light quarks (u, d, s) fix no scale of their own, so they meet the outside scale the PDG quotes, `MS-bar(2 GeV)`, and their content is the ratios ([`bottom_coordinate.py`](tests/probes/bottom_coordinate.py) B5). The charm pole reference near 1.67 GeV is a different coordinate, not a test of the reading. The Koide relation is an on-shell statement: transported to `M_Z`, the measured lepton masses give 0.17%. The claim is always the completed reading at its stated coordinate, never a relation at every scale. The coordinate free content of the light sector is its RG invariant ratios: `m_u/m_d = 38/83` (−0.9σ vs PDG 0.473(17)), `m_s/m_ud = 27.318` (+0.2σ vs 27.30(8)), `Q_ellipse = 22.383` (+0.4σ dispersive, −0.2σ FLAG lattice). See `masses.py` for the full treatment.

## What closes

A substrate self-interferes, and many patterns form. Most do not close. We call a pattern closed when it persists, first on itself, since there is one field to begin with, and then by binding with other structures. Some lanes (candidate closure routes) make electron like objects whose ratios do not carry on to the next sector. Others make quark like objects that never bind. These lanes are eliminated because they stop. One lane carries on: protected `G₂` forgetting applied exactly once. We call it forgetting because the pattern drops the label it inherited. It meets six consistency gates, the lane's Gates 1 to 6. The embedding scan and the gravity lane each have their own six. The gates and their scan are the searchlight's bookkeeping, not a mechanism. The substrate either closes or does not. The scan is the computed record that no other embedding passes ([`wiring.py`](interference/wiring.py), [`embedding_uniqueness.py`](interference/searchlight/embedding_uniqueness.py)). It runs on Lie table invariants alone. Its nearest rival, `E₈ ⊃ E₇ × A₁`, matches every count and fails on its centres: each half carries a built in `Z₂` label, and here every label must emerge.

That surviving lane becomes visible at depth three as one algebra:

```
14  +  52  +  182  =  248  =  dim(E₈)          E₈(1) ⊃ G₂(1) × F₄(1)
gauge   matter   bridge                         c: 14/5 + 26/5 = 8, exact
        + Higgs  → gravity                      248 → (14,1) ⊕ (1,52) ⊕ (7,26)
```

Every degree of freedom of `E₈` has a physical job. Nothing is left over. We call the 182 modes that belong to both sides the bridge. The searchlight shows the bridge only as an amount with no identity. Gravity's strength is read at depth four. The audit is in [`interference/__init__.py`](interference/__init__.py).

The same rule works at every scale. Particles, atoms and orbits last because they closed ([`spinning_lump.py`](tests/probes/spinning_lump.py), [`dimension_by_closure.py`](tests/probes/dimension_by_closure.py)), and solar systems and galaxies are the structures that closed and held together. What we see is what closed.

## The searchlight

Self-referencing can run arbitrarily deep, but a normed division algebra can only track it through three layers of compositional history (Hurwitz's theorem). We call the octonionic algebra the searchlight because it is used to locate the structure. The octonions work. The algebra and its automorphism group `G₂` fix the charged lepton masses to 0.11% from the Planck mass, with no adjustable parameter ([`gravity_resolution.py`](tests/probes/gravity_resolution.py)). That is the reason to follow them further. The octonions reduced blind interference fluctuations to seven directions. Through the unique `(7,26)` bridge they reduced the search to a finite 7×26 one. That is why the closing loop could be found at all. The engine never imports the searchlight ([`octonions.py`](interference/searchlight/octonions.py)).

Picture a Chladni plate: sand settling where a vibrating plate stays still. The sand is the physics interfering with itself, the pattern it traces is what persists, and the octonions are the resolution of our reading, three layers of phase. The searchlight limits what can be tracked, not what exists. Backreaction is present at every depth. The pattern becomes visible at depth three and gains finer structure as later rounds are evaluated, as the figure on the plate grows finer. The rounds past three are carried by the recursive web, not by extending the Cayley–Dickson tower.

The fine structure constant shows it. The EM standing wave interferes with itself through the bridge, and that self loop, its first echo, is the factor `(1 − 1/(2π))` in `1/α(0)`. Depth four gives the finer figure, `137.035999050`.

## What mass is

A particle is a closed standing wave in the field, whose phase circulates at one fixed frequency. It needs nothing around it to hold it together: it is a self-trapped lump ([`lump_in_empty_field.py`](tests/probes/lump_in_empty_field.py)). That frequency is the mass, `E = ħω`. A heavier particle is "heavy" only in that its internal clock is faster.

The mass construction has three clock settings because it uses three child labels with `Z₃` cyclic symmetry (`a → b → c → a`). Three is not a choice. The closing lane's `G₂ ⊃ SU(3)` supplies a `Z₃` centre, and a single sector changing insertion first returns to its sector at third order (`tr S = tr S² = 0`, `tr S³ = 3`, [`masses.py`](interference/masses.py)), so within a sector the first closure is the three cycle. The self loop and the two cycle run between the `G₂` and `F₄` sectors, not within one. When the bias that singles out one child label is erased (protected forgetting), the resulting `Z₃`-circulant has three eigenstates identified with the electron, muon, and tau generations. The circulant fixes the mass ratios. The electron fixes their dimensional unit. `m_μ` and `m_τ` are then determined by `m_e` alone.

**Lepton mass chain.** The calculation uses Brannen's 2006 circulant form. The `G₂ → SU(3)` Fano plane calculation gives the Clebsch-Gordan ratio `√2`. The closing lane's `SU(3)₃` modular data have canonical positive spherical dimension `d(1,0) = 2`. The channel reading map combines these data with two cycle orientations and gives `B/A = √2`. The circulant identity then gives `Q₀ = 2/3`. The lightest triality changing primary has Sugawara weight `h = 2/9`, and the mass phase map sets `θ = h`. This is the only positive, nondegenerate value in the committed angle menu. The depth four backreaction contributes −9.8 ppm to the muon to electron ratio, and the measurement resolves it. With `m_e` as the dimensional anchor, the calculation reproduces `m_μ` to 0.0000003% and `m_τ` to 0.0012%.

Only one lane closes the leptons, the quarks and gravity together (Gate 6 in [`interference/__init__.py`](interference/__init__.py)). Lanes that close the leptons alone stop there. In the lane that closes, all three come from the same structure. The universe does not have to get lucky twice. The lepton standing wave closes without involving the embedding and sits at the confinement scale. The quark standing wave closes through the embedding and sits at the electroweak scale. The three generations of each come from the same `Z₃`, not from triality. The mass sector is one generator plus a grammar: the lepton circulant is the generator, and the quark masses are arithmetic on it. The full mass chain is in [`interference/__init__.py`](interference/__init__.py).

## What gravity is

Mass, above, is a clock. Gravity is the effect of that ticking on the shared background, seen from outside.

A standing wave touches the background at its edge, and the background starts moving too. The background is not something else. It is the same field, the part all standing waves share, called the common mode. Every standing wave moves it, and they move it together, which means less friction than moving it alone. Other matter follows that shared motion. Having mass and sourcing gravity are the same event.

**Gravity is not a fifth force added on top of matter. It is the motion that matter gives the background, and that other matter follows.** The full treatment is in [`gravity.py`](interference/gravity.py) and [`interference/__init__.py`](interference/__init__.py).

The strength of gravity is the anchor inversion `m_e → M_Pl` (+22 ppm) read through the common mode: `G M_b² = 3Q_l − 1`, the lepton circulant's Koide moment at depth four, where `M_b` is the mass the inversion gives. One of nine readings of this count survives ([`common_mode_count.py`](tests/probes/common_mode_count.py)). The gravity lane has six gates: sign, universality, magnitude, one cone, tensor carrier, and no preferred location. Each names the tests that derive it and the case in which it fails ([`gravity.py`](interference/gravity.py), [`test_gravity_gates.py`](tests/common_mode/test_gravity_gates.py)).

## Charges, mixing, couplings, gravity, dark sector

| Sector                          | Result                                                                                    | Reference                                                      | Status                                                                                                                                                                                                                                   |
| :------------------------------ | :---------------------------------------------------------------------------------------- | :------------------------------------------------------------- | :--------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------- |
| Charges and colours             | `Q_u = d₁₀/d₁₁ = 2/3`, `Q_d = 1/d₁₁ = 1/3`, `N_c = d₁₁ = 3`                               | Standard Model                                                 | exact. Read off the four integers (`d₁₀ = 2`, `d₁₁ = 3`, `n₇ = 7`, `n₂₆ = 26`) by one dictionary, an identification stated in [`root.py`](interference/root.py)                                                                          |
| Electroweak scale `v_EW`        | 246.219645 GeV                                                                            | 246.219640 GeV (from G_F)                                      | +0.02 ppm                                                                                                                                                                                                                                |
| Fine structure `1/α(0)`         | 137.035999050                                                                             | CODATA 137.035999177(21)                                       | −6.1σ vs CODATA, whose inputs disagree: +0.13σ vs Cs, −14σ vs Rb, −7.8σ vs the electron moment. The framework commits to Cs. A resolution away from Cs kills it                                                                          |
| CKM (15 comparison coordinates) | `λ = 73/324` = 0.22531, `A = √(2/3)` = 0.81650, `ρ̄ = √2/9` = 0.15713, `η̄ = π/9` = 0.34907 | PDG 2024: 0.22501, 0.826, 0.1591, 0.3523                       | pulls +0.44σ, −0.59σ, −0.21σ, −0.44σ. Over all 15 coordinates the diagonal pull score/coordinate is 0.21 and the max marginal pull 0.7σ. Without a joint covariance model this is a descriptive score, not χ²                            |
| PMNS (3 correlated angles)      | `sin²θ₁₂ = 0.30783`, `sin²θ₂₃ = 0.56139`, `sin²θ₁₃ = 0.02190`, `δ_CP = 275.74°`           | Frozen NuFit 6.0 NO snapshot, IC19 without SK atmospheric data | pulls +0.1σ, +0.0σ, −0.1σ. Diagonal pull score/angle = 0.00. The rephasing invariant `δ_CP` lies inside all NuFIT 6.0 3σ ranges. Symmetric marginal errors and no covariance make this descriptive rather than χ²                        |
| CP violation                    | one global orientation bit, visible at depth three as the oriented Fano plane             |                                                                | Reversing the orientation flips `η̄`, `J_CKM` and `J_lep` together, and leaves CP-even quantities unchanged ([`orientation_bit.py`](tests/probes/orientation_bit.py))                                                                     |
| Strong CP                       | `θ̄ = 0 mod 2π`                                                                            | neutron EDM bound                                              | The full record rule is the records primitive ontology's own. A measured neutron EDM attributable to `θ̄ ≠ 0` kills it ([derivation](interference/couplings.py), [supporting probe](tests/probes/strong_cp.py))                           |
| Strong coupling `α_s(M_Z)`      | 0.1187                                                                                    | PDG 0.1180(9)                                                  | +0.8σ. `π/32` exact at the engine's own matching scale `μ* = M_Pl e^{−(9π²/2 − 6)}` = 253.5 GeV. The derived 112 GeV threshold is matched there, then standard running carries it to `M_Z` ([`couplings.py`](interference/couplings.py)) |
| Weinberg angle `sin²θ_W`        | 0.231285                                                                                  | PDG 0.23129(4)                                                 | pull −0.11σ (`3/13 + (2/3)²·α/(2π)`)                                                                                                                                                                                                     |
| W mass `M_W`                    | 80.356 GeV                                                                                | 80.3625(77) world avg, without CDF II                          | pull −0.86σ                                                                                                                                                                                                                              |
| Z mass `M_Z`                    | 91.189 GeV                                                                                | 91.188 GeV                                                     | +0.0010%                                                                                                                                                                                                                                 |
| Newton's constant `G`           | 6.673936×10⁻¹¹                                                                            | CODATA 6.67430(15)×10⁻¹¹                                       | −2.43σ under CODATA's multiplicative combination, within 1σ under an added spread or the unweighted median ([`g_measurements.py`](tests/probes/g_measurements.py) G6)                                                                    |
| Dark / baryon ratio `Ω_DM/Ω_b`  | `2π − 1` = 5.2832                                                                         | Planck 5.364                                                   | pull −1.26σ (ACT DR6 +1.24σ)                                                                                                                                                                                                             |

**Where mixing lives** is itself an executable theorem. Two `Z₃`-equivariant transports commute and give `V = 1` exactly, so mixing is not a sector transport. It enters as four readings of the solved `D⁽⁶⁾*` boundary, one per face. These are fixed engine constants with no continuous freedom ([`mixing_z3_dichotomy.py`](tests/probes/mixing_z3_dichotomy.py)). The per face grading is in [`mixing.py`](interference/mixing.py).

**PMNS construction.** Identified conjugation orbit TBM map with `U_e = R₂₃(−φ)R₁₃(θ_C,δ)`. The construction uses no new engine numbers. Two data blind gates fix the sign of `δ_CP`: the lepton sector's own pairing and the charge dictionary. The NuFIT ranges confirm it ([`pmns_sign_bits.py`](tests/probes/pmns_sign_bits.py)).

**Neutrino rank and the vacuum term.** The searchlight forces the shape of the neutrino sector at depth three: Dirac masses, the two F₄ singlets as the right handed halves, the lightest neutrino massless, and no neutrinoless double beta decay ([`neutrino_mass_term.py`](tests/probes/neutrino_mass_term.py)). An observed neutrinoless double beta decay or a third nonzero mass kills it. Either ordering is allowed (`m₁ = 0` for normal, `m₃ = 0` for inverted). The vacuum term has one closing form, the traceless one, with Λ an integration constant ([`lambda_lane.py`](tests/probes/lambda_lane.py)).

## What would falsify it

- **Fine structure:** a resolution of the recoil dispute away from Cs.
- **Strong CP:** a measured neutron EDM attributable to `θ̄ ≠ 0`.
- **Matter:** any confirmed proton decay, or any fourth generation fermion.
- **Neutrinos:** an observed neutrinoless double beta decay, or three nonzero masses.
- **Gravity:** a `G` at 1e-5 that excludes 6.673936×10⁻¹¹, a tensor speed off `c`, or a scalar or vector polarization of gravitational waves.
- **Dark sector:** Planck and ACT converging away from `2π − 1`, any confirmed nongravitational dark matter detection, or a confirmed evolving dark energy.
- **Quark masses:** a converged lattice `m_s/m_ud` that excludes 27.318, a lattice `m_d − m_u` that excludes `5 m_e`, or a bottom mass residual that persists beyond 3σ.

Each is stated beside its derivation in [`interference/`](interference/).

## Where the questions end

The engine takes one number, and even that number is a choice of unit, not physics. The ratio `m_e/M_Pl` is itself derived, so the dimensionless output takes no input at all. How strongly the substrate interferes is not a second input either. It is what is being derived, one channel at a time. What the axiom cannot explain is why the amplitude is nonzero at all. Self-presence is universal, not conditional: the empty world is present to itself too, and precisely because it is nothing the self-touching generates no amplitude. That is not an exception to the axiom but its trivial fixed point: the zero orbit of the engine's recursion `x = b + W(x)`, a base plus its backreaction, zero in and zero out. Nothing does not escape the axiom. It simply never closes into anything further.

## Architecture

The derivation lives in the [`interference/`](interference/) package as one dependency chain. The checks live in [`tests/`](tests/), one folder per branch (foundations, masses, couplings, mixing, common mode, substrate, audit). Freezes pin the numbers, probes cover mechanisms and falsifiers, and the substrate and audit instruments provide numerical checks. The derivation modules expose `derive` functions, and [`run.py`](interference/run.py) calls them in dependency order. The full narrative follows that order in [`interference/__init__.py`](interference/__init__.py).

| Module           | Role                                                                                                                                                                                                 |
| :--------------- | :--------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------- |
| `root.py`        | Embedding, Casimirs, central charges, the recursive web, `M_Pl` from the `m_e` anchor. The four integers are the depth 3 searchlight's vocabulary, read from `wiring.py`                             |
| `masses.py`      | All nine masses: Brannen Z₃ leptons, F₄ quarks, `v_EW`                                                                                                                                               |
| `words.py`       | The generation word lemma: the up quark bases as walk counts on the `D⁽⁶⁾` graph                                                                                                                     |
| `mixing.py`      | WZW/D⁽⁶⁾ boundary data, braiding phase, CKM parameter map, PMNS conjugation orbit TBM construction                                                                                                   |
| `couplings.py`   | `α_s` (WZW cancellation at μ*), `α(0)` from bridge self-interference, strong CP `θ̄`                                                                                                                  |
| `gravity.py`     | Induced gravity ledger, the six gravity gates, neutrinos                                                                                                                                             |
| `boundary.py`    | The one list of rows at the boundary `M_b`, read by both the running and the stiffness                                                                                                               |
| `higgs_ew.py`    | SM RGE transport, Higgs quartic boundary, M_W, M_Z, import audit                                                                                                                                     |
| `dark_sector.py` | `Ω_DM/Ω_b = 2π − 1` from the bridge's normalized response                                                                                                                                            |
| `wiring.py`      | Closure residual scan over the candidate menus. The four integers are never an input                                                                                                                 |
| `reference.py`   | The one home of measured reference data                                                                                                                                                              |
| `searchlight/`   | The octonions: `G₂/SU(3)` CG verification, embedding uniqueness through six coherence conditions on parent/factor pairs, protected forgetting. The one subdirectory, and the engine never imports it |

## Contributing

Verification, critique, tooling, and candidate derivations that come with a committed edge menu and stated kill conditions are welcome. Corrections with anything adjustable in them are not, because there is nothing here to tune.

## Paper

- The Octavian Coherence Gate: The Four Irreducible Integers of the E₈⁽¹⁾ ⊃ G₂⁽¹⁾ × F₄⁽¹⁾ Conformal Embedding ([10.5281/zenodo.20493955](https://doi.org/10.5281/zenodo.20493955)). The four integers and the uniqueness of the embedding. The chain from the integers to the scorecard is this repository.

Related records: The Innocent Lepton ([10.5281/zenodo.19899091](https://doi.org/10.5281/zenodo.19899091)), One Substrate, Three Generations ([10.5281/zenodo.20069456](https://doi.org/10.5281/zenodo.20069456)), The Echo of Standing Waves ([10.5281/zenodo.20144381](https://doi.org/10.5281/zenodo.20144381)).

Cite as: Kahsay, Kibrom Kidane (2026). One-field. https://github.com/kuwrom/one-field, with the Octavian Coherence Gate paper. See also [`CITATION.cff`](CITATION.cff).

## License

MIT. See [`LICENSE`](LICENSE).
