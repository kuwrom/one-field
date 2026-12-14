"""From self-presence to three eigenstates (draft)
===============================================

DRAFT.  This probe is for verification.  The statements T1 through T8 are computed and
checked in run().  No scorecard number depends on it.

THE QUESTION.  Why something rather than nothing?

To be is, minimally, to be self-present.

In self-presence, what is present and that to which it is present are
the same. This identity specifies neither a quantity nor a unit of measure.

Any proposed cause of being would itself have to be.
Absolute nothingness cannot contain anything or separate being from itself.

What lies between the particles of a medium? What appears to be a gap itself
contains a medium. A true gap would not transfer anything. If the medium in
the gap has particles and gaps of its own, the same holds for it. This cannot
continue without end. At some point there is a medium with no gaps.
Self-presence requires no transfer between separate objects. The absence of a
particular object does not interrupt being. This is the sense in which we
infer continuity.

The substrate, or bare medium (Medium 1), refers to being without specifying
its composition, geometry or scale. A question about quantity requires a
measure. A question about change requires distinguishable states and an
order. Each question applies only where its terms have meaning.

To exist as something in particular is to be distinguishable through
relationships. If only one response is possible, repeating it cannot
produce a distinction. A relation registers the presence of another
if its response changes when that other relation alone is absent.
The response is itself a relation that can be registered in turn.

A pattern persists when its relationships renew the conditions for their
own response. We call this closure. A pattern that closes can join
other patterns and participate in a larger closure. Groups of persistent
patterns can form an emergent medium (Medium 2).

We are describing the same reality twice. Questions of amount and motion
arise in Medium 2, where there are distinguishable patterns, measures and
an order of change. It is in Medium 2 that we distinguish regions of space.
A pattern moves when successive regions sustain it. This requires no motion
of the substrate. It addresses the problem of motion without a void raised
by Parmenides and Melissus.

Put an object in a container. The states in the network of self-relations
change. Take it out, and they change again. The object and the gap around
it are states of the same network.

Now remove every object. What makes it possible to put one back?

The network can still register a state. When we say there is nothing
in the container, we can still identify where an object could be.
The gap is part of the medium. If we take away the relationships that
distinguish that place, what place is left to call empty?

The network of self-relations creates the distinction between what we call
something and what we call nothing.

Being holds whatever exists. Any further container would itself have
to be. Space, in the sense of a place that can hold an object, belongs
to Medium 2.

Elsewhere in the repo the word substrate names the three-component field
(tests/substrate/). That field belongs to Medium 2, where we measure
phase, amplitude and interference.

COMPARISON AND RENEWAL

Two selections touch when they share a part. How much they share
depends on how we measure it.

  T1 (contact fixes no amount).  Contact, order and containment agree for the measures x and x² on
     1,296 pairs of intervals.  The two measures give the left half 1/2 and 1/4.

Take the area A inside a small circle and the area B inside a larger
circle enclosing it. Their difference is the ring C, present in B
and absent from A. This distinction can itself enter another
comparison. Compare B with C and recover A. Compare C with A and
recover B.

  T2 (two give three).  The symmetric difference consists of the parts belonging to just one
     selection.  Starting with two distinct nonempty selections A and B, comparison gives their
     difference C.  Comparing any two of A, B and C gives the third.  Comparing any selection
     with itself gives the empty selection.  These four close under comparison.

All three comparisons hold at once. Which rules can carry the three
roles through a cycle? For the elementary cycle we require each active
role to change at every step and eventually return to itself.

  T3 (the cycle).  Of the 64 rules that keep the empty selection empty, 27 keep all active roles
     active and 6 of those are reversible.  Only 2 of the 6 move every active role.  They give the cycle
     A → B → C → A and its inverse.
     Three independent selections give seven roles.  Of the 168 reversible rules preserving
     comparison, 48 move every active role.  Each generates one of eight cyclic groups of order seven.
     With one role kept the other six form three pairs, and the 8 rules that move every pair act
     on the pairs as the cycle of three and its inverse.

THE NETWORK EXPERIMENT

Can a group sustain this cycle one state at a time? Join three places
in a triangle with a branching tree at each corner. Mark the ends of
one edge. Each marked neighbour contributes one touch. All places
answer together from their current touches and store no earlier state.

A place can be quiet or active. It remains present in either case.
With no touches it is quiet. For this experiment we require every
touch to register in every arrangement.
Remove the touches one at a time. Each removal switches the answer.
Since we end at quiet, the place was active exactly when the number
of touches was odd.

Read the two ends of that edge as the core and their neighbours along
the branches as the ring. Together they form the window.

  T4 (a network runs the cycle).  The window reads core (A), whole (B), ring (C), core (A).
     Its current marks (x, y) answer (x XOR y, x).  With three contacts per interior place the
     window answers as one unit for 4 of the 32 arrangements of its five outside neighbours.
     Of the eight rules that depend only on the count and leave an untouched place quiet,
     two begin A, B, C, A.  Only the odd rule follows that return with B, C.
  T5 (the wave).  Fixed groups read in order show a front that advances one group per step.  Phase
     and amplitude are computed from the current answers of adjoining groups.  Three adjoining
     windows that read A, B and C have zero total contrast.  All three are active.  The wave
     persists with 3, 5 or 7 contacts per interior place.  With 4 or 6 the window breaks the
     sequence.  One marked edge on a polygon of n corners returns after n steps.

TWO ROUTES TO THE SAME EIGENSTATES

  T6 (first route).  The window's shift S has tr S = tr S² = 0 and tr S³ = 3.  Its eigenvalues are
     the three cube roots of one.
  T7 (second route).  The centre of the engine's SU(3) is the three scalars z with z³ = 1.  At the
     engine's level the lightest charged pair is (1,0) and (0,1).  Inserting (1,0) shifts the three
     centre labels by one.
  T8 (where the routes meet).  With the first role and the direction named, the two shifts are one
     matrix with one set of eigenprojectors.  The readings of T5 are its mode coefficients,
     √3 V†f = (occupancy, Z, conjugate(Z)).  A Hermitian observable that names no first role is
     Δ = aI + bS + conjugate(b)S†, with Δ_k = a + 2|b| cos(arg b + 2πk/3).  With b real two gaps
     coincide.  With the engine's B/A and θ (interference/root.py) the three gaps are the engine's
     lepton gaps, and Q₀ = 2/3.

CONTROLS (run after T8).  Each control uses another rule, another network or the effective field
and reports what it gives.
  A threshold rule.  Updated all at once, one arrangement of seven places with four contacts each
     returns after three updates.
  A graded rule.  Places that answer alike sort into 6 groups at 64, 128 and 256 samples.
  Averages over regions.  Four regional averages stay zero while eight show the disturbance.
  Signed amounts on six places.  The part of the response that lasts returns after three steps with
     at most four contacts per place.
  Two disturbances in one field.  The error of adding them falls from 3.67% to 0.90% as their widths
     go from 12 to 96.
  A quadratic answer.  Groups of 3 to 12 patches reproduce a missing member.  Pairs suffice at 3.
  One real profile.  A shift of position by a third of the period reads as a turn of a third.
  A phase fit.  The median error is 0.14° on one wavelength and 78.89° on an eighth.
  Planar and three dimensional profiles.  They first return after 3 and 6 steps.
  Three, seven and fifteen joined by lasting links.  Joined to a three, a larger cycle never
     continues: 0 of 1,512 wirings and link sets with seven, 0 of 48,960 with fifteen.  The three
     continues in 144 and in 5,184 of them.  Joined to a seven, a fifteen continues in 17,280 of
     4,717,440.
  The engine's octonion table.  96 changes of the seven units keep e₇, all unitary with determinant
     one on z₁, z₂, z₃.  The 32 that move every pair have tr S = tr S² = 0 and tr S³ = 3.  At the
     fourth doubling all 35 closed threes keep |xy| = |x||y| and 8 of the 15 closed sevens do.
  Two patches of the effective field.  The three placements of one patch keep every amount and give
     the rates 0, +√3/2 and −√3/2 into the other.  Evolved freely the pair returns, and its two
     middle marks have equal amounts and opposite rates.
  The gradient energy.  A deformation by s at fixed volume costs (s−1)²(2s+1)/(3s²) in units of K.

RESULT.  Two distinct nonempty selections give three roles (T2).  The conditions on renewal leave
one cycle and its inverse (T3).  Places that store no earlier state run the cycle (T4), and groups
of places read it as a wave with phase and amplitude (T5).  The cycle's shift S has the same matrix
as the engine's shift of the three centre labels, and the engine's lepton gaps are the eigenvalues
of an observable that commutes with it (T6 to T8).

Usage: python3 tests/probes/self_touch.py           (statements, controls and result, a few seconds)
       python3 tests/probes/self_touch.py --brief   (all checks, one page)
"""

from inspect import cleandoc

import numpy as np

if __package__:
    from ._touch import clocks, competition, fields, modes, network, regions, seven, wave
else:
    from _touch import clocks, competition, fields, modes, network, regions, seven, wave


def conclusion():
    """From a distinction to a thing

    Comparison gives three active roles. The conditions on renewal
    leave two directions around one cycle. In the experiment we supply
    the contacts, mark one edge and update all places together. The
    group repeats A → B → C → A.

    The current relationships determine the next response. A record of
    earlier states exists only if some present relationship distinguishes
    their histories. A cycle can persist without retaining such a record.

    In T5 the groups remain fixed while their collective response
    propagates. Phase and amplitude describe that response. The update
    requires neither. A group's response can constrain its members.
    The gradient law gives the cost of a deformation.

    The probe verifies the common eigenprojectors and checks the mass gaps
    with the engine's coefficients. The wider framework examines binding
    and gravity separately. At each scale, the relationships determine
    which structures can be identified and how they persist.
    """


def frozen(r):
    """Printed numbers that the sections do not assert."""
    def close(got, want, tol):
        return np.allclose(got, want, rtol=0, atol=tol)

    assert r["regions"][6] == (3906, 602, 19502)
    assert r["degrees"] == (3, 3, 3, 6, 3, 3, 3)
    assert r["units"] == (2, 2, 4, 8, 16, 32, 64, 64)
    assert r["populations"] == 39711
    frames = np.asarray(r["frames"])
    assert np.array_equal(frames[1:, 1:], frames[:-1, :-1])
    assert close(r["pulse_errors"], (.03666, .02588, .01601, .00903), 5e-6)
    assert r["clearing"][0] < .001 and r["clearing"][1] > .2
    assert close(r["uncertainty"], (.14, .70, 11.95, 78.89), .01)
    flips = r["competition"]["flips"]
    assert flips[7, "one contact"] > .84 and flips[7, "uniform"] < .47
    times, amounts, flow = r["orbit"]
    assert close(times, (0, .196453, .461366, .657819), 1e-6)
    assert close(amounts, (1, 1.305435, 1.305435, 1), 1e-6)
    assert close(flow, (0, 1.901910, -1.901910, 0), 1e-6)


def statements(report, section):
    """T1 to T8 in order. The engine is first loaded in T7."""
    patches, rulers = section(regions.amount)
    report(f"    {patches:,} pairs agree on contact. The same share measures {rulers[0]} or {rulers[1]}.")

    report("\n" + cleandoc(regions.distinctions.__doc__) + "\n")
    checks = {n: regions.distinctions(n) for n in (5, 6)}
    for n, (pairs_seen, nested, missed) in checks.items():
        report(f"    {2**(3*n):,} triples, {pairs_seen:,} distinct ordered pairs, {nested} nested.")
        report(f"    Whole window flags miss {missed:,} distinctions recovered by subprobes.")

    counts, moving, roles = section(network.elementary)
    report(f"    Quiet fixed → activity retained → reversible → every role changes   {counts}")
    report(f"    Seven roles. Preserve comparison → every role changes → groups   {roles[:3]}")
    report(f"    One role kept → every pair changes   {roles[3:]}")

    shift, matched, sequences, units = section(network.live_source, moving)
    report(f"    {sum(units)} places grouped by response. Group sizes   {units}")
    report(f"    Matching exteriors per reading out of 32   {matched}")
    for rule, seq in sequences.items():
        report(f"    Answers to 0, 1, 2, 3 contributions   {rule}   {seq}")

    errors, populations, frames = section(wave.wave)
    report("    Step      Fixed groups")
    report("              0 1 2 3 4 5")
    for t, frame in enumerate(frames, 1):
        report(f"      {t}       " + " ".join(map(str, frame)))
    report("    Group 2 reads 0 → 1 → 1 → 0 as the front passes.")
    for degree, error in errors.items():
        report(f"    {degree} contacts per interior place, largest error {error:.3g}")
    report(f"    {populations:,} compositions of 60 windows, including partial occupancy.")
    report("    Open tree gives a front and then steady activity. All three corners give period two.")
    report("    One edge on polygons of length 3 through 64 returns at the length of the polygon.")
    report("    Two opposite edges of a six cycle also give period three.")

    touch = section(modes.touch_modes, shift)
    report(f"    Measured S in the order core, whole, ring\n{shift}")
    report(f"    Traces of S, S² and S³   {touch[0]}")
    group = section(modes.su3_modes)
    report("    Charge one shift of the centre labels\n" + str(group[0].astype(int)))
    gaps, q0 = section(modes.spectrum, shift, touch, group)
    report("    Three matching eigenprojectors. Normalized gaps with engine coefficients")
    for name in ("e", "mu", "tau"):
        report(f"      {name:<3}   {gaps[name]:.12f}")
    report(f"    Q₀ = {q0:.12f}")
    return dict(rulers=rulers, regions=checks, counts=counts, roles=roles, matched=matched,
                sequences=sequences, units=units, errors=errors, populations=populations,
                frames=frames, shift=shift, traces=touch[0], projectors=touch[2],
                characters=group[1], vectors=group[2], gaps=gaps, q0=q0)


def controls(report, section, shift, vectors):
    """The controls in order."""
    degrees = section(regions.shared_support)
    report(f"    Present contact counts, one per member   {degrees}")
    groups = section(regions.responding_regions)
    report(f"    Groups at 64, 128 and 256 samples   {groups}. Other preparations can differ.")
    beta, visible = section(regions.resolution)
    report(f"    Missed coupling β = {beta:.6f}. Four averages vanish, eight alternate ±{visible:.6f}.")
    rank = section(regions.contact_count)
    report(f"    Six places, twenty directed inputs. M⁷ = M⁴. M⁶ projects onto {rank} dimensions.")

    pulse_errors, local, elsewhere = section(fields.broad_pulses)
    report("    Addition error for widths 12, 24, 48, 96   " + "  ".join(f"{e:.2%}" for e in pulse_errors))
    report(f"    After 40 steps, error at center {local:.3%}, largest error anywhere {elsewhere:.2%}.")
    section(fields.collective_balance)
    report("    Groups of sizes 3 to 12 recover one missing member. Pairs suffice only at 3 here.")
    angles = section(fields.snapshot)
    report(f"    One snapshot predictions and measured displacements agree at {angles} degrees.")
    uncertainty = section(fields.phase_window)
    report("    Median error at 1, ½, ¼, ⅛ wavelength   " + "  ".join(f"{e:.2f}°" for e in uncertainty))
    periods = section(fields.spatial_returns)
    report(f"    First returns of the planar and three dimensional profiles   {periods}")

    trials = section(competition.competition)
    competition.report_competition(report, trials)
    joined = section(seven.linked)
    report("    Joined cycles    Wirings and link sets    Smaller continues    Larger continues")
    for (small, large), (total, first, second) in joined.items():
        report(f"      {small:>2} with {large:>2} {total:>20,} {first:>20,} {second:>19,}")
    table = section(seven.octonion_table)
    report(f"    {table['labels']} of 5,040 labellings give e_a e_b = ± e_(a XOR b)."
           f" {table['changes']:,} changes preserve the product.")
    report(f"    {table['kept']} keep e₇. {table['moving']} move every pair."
           f" Traces of S, S² and S³   {table['traces']}")
    report("    Fourth doubling. {1} of {0} closed threes and {3} of {2} closed sevens keep |xy| = |x||y|."
           .format(*table["threes"], *table["sevens"]))

    rates = section(clocks.clock_reference, shift, vectors)
    report("    Rates into the reference   " + "  ".join(f"{rate:+.6f}" for rate in rates))
    times, amounts, flow = section(clocks.clock_orbit)
    report("    Mark    Model time      Amount in Y      Rate into Y")
    for mark, t, n, rate in zip("ABCA", times, amounts, flow):
        if abs(rate) < 1e-10:
            rate = 0.
        report(f"      {mark}       {t:.6f}         {n:.6f}        {rate:+.6f}")
    minimum, costs = section(clocks.resistance)
    report(f"    Minimum contact {minimum:.4f}. Extra energy at s = 0.9, 1, 1.1 in units of K")
    report("    " + "  ".join(f"{c:.6f}" for c in costs))
    return dict(degrees=degrees, groups=groups, missed_coupling=beta, visible=visible, rank=rank,
                pulse_errors=pulse_errors, clearing=(local, elsewhere), angles=angles,
                uncertainty=uncertainty, spatial_periods=periods, competition=trials, rates=rates,
                joined=joined, octonion=table,
                orbit=(times, amounts, flow), minimum=minimum, costs=costs)


def run(report=print):
    """Run the statements, then the controls. Return the witnesses."""
    def section(function, *args):
        report("")
        report(cleandoc(function.__doc__))
        report("")
        return function(*args)

    report(cleandoc(__doc__))
    result = statements(report, section)
    report("\nCONTROLS")
    result.update(controls(report, section, result["shift"], result["vectors"]))
    report("\n" + cleandoc(conclusion.__doc__) + "\n")
    frozen(result)
    return result


def brief(report=print):
    """Run all checks and show one page of observations."""
    r = run(report=lambda _: None)
    report("Why something rather than nothing?")
    report("To be is, minimally, to be self-present.")
    report("In self-presence, what is present and that to which it is present are the same.")
    report("Any proposed cause of being would itself have to be.")
    report("Medium 1 and Medium 2 describe the same reality. Medium 1 names bare being.")
    report("In Medium 2 we distinguish patterns and regions of space, measure amounts and observe motion.")
    report("Being holds whatever exists. Any further container would itself have to be.")
    report("Remove every object from a container. What makes it possible to put one back?")
    report("We can still identify where an object could be. The gap is part of the medium.")
    report("The network of self-relations creates the distinction between what we call")
    report("something and what we call nothing.")
    report("A relation registers the presence of another if its response changes")
    report("when that other relation alone is absent. The response can itself be registered.")
    report("A pattern closes when it renews the conditions for its own response.")
    report("Patterns that close can join and sustain a larger pattern.")
    report("\nComparison and renewal")
    report("A nonempty selection overlaps itself completely and differs from itself nowhere.")
    report("Compare the areas A and B inside two nested circles. Their difference is the ring C.")
    report("The ring is present in B and absent from A. It can enter the same comparison.")
    report("Comparing B with C gives A, and C with A gives B.")
    report("All three comparisons hold at once. Which rules can renew these roles in succession?")
    total, active, reversible, moving = r["counts"]
    report(f"Of {total} rules fixing the empty selection, {active} keep all active roles active.")
    report(f"Of these, {reversible} are reversible.")
    report(f"Only {moving} of the reversible rules move every active role at each step.")
    report("They give A → B → C → A and its inverse.")
    report("\nThe network experiment")
    report("Mark the ends of one edge of a triangle with branching trees. All places answer together.")
    report("Each marked neighbour contributes one touch. A place can be quiet or active.")
    report("It remains present in either case.")
    report("With no touches it is quiet. Require each touch to register whatever the others do.")
    report("Each removal switches the answer, so exactly the odd counts give an active reply.")
    report("The source cycles through core alone (A), core and ring (B), ring alone (C).")
    report("Each column tracks one fixed group.")
    report("Follow the third column down. Its reading goes 0 → 1 → 1 → 0.")
    report("The group stays where it is. The wave passes through it.")
    for frame in r["frames"]:
        report("    " + " ".join(map(str, frame)))
    report("Phase measures relative timing. Three active windows reading A, B and C have zero total contrast.")
    report("\nTwo routes to the same eigenstates")
    report(f"The measured shift matches the SU(3) sector shift. Traces   {r['traces']}.")
    report("Their three eigenprojectors agree. The modes give occupancy and the two")
    report("conjugate contrasts. The engine supplies the numerical mass coefficients.")
    report(f"With those coefficients Q₀ = {r['q0']:.12f}.")
    report("Run without --brief for the statements, the controls and the result.")
    return r


if __name__ == "__main__":
    import argparse

    parser = argparse.ArgumentParser(description="From self-presence to three eigenstates")
    parser.add_argument("--brief", action="store_true", help="all checks with a one page report")
    brief() if parser.parse_args().brief else run()
