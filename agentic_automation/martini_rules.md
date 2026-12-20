# Martini 3 bonded-parameter rules (small molecules)

These are working rules for choosing and refining bonded terms. Sources are in brackets; see the list
at the bottom. When a guideline conflicts with the AA data, the data wins, but write the deviation
down. This never applies to hard limits: the angle k cap, the constraint conversion threshold, at most
4 constraints per bead, the staging of terms, "no dihedral without its angles", type 10 for angles in
a dihedral, and no bond-length scaling for SASA always hold.

Existing or published Martini topologies of similar molecules may not follow these rules (for
example, harmonic bonds stiffer than the constraint threshold, angle k above the cap, or terms chosen
by criteria not written here). **When such a topology and these rules disagree, follow these rules.**
Use existing topologies to see how others built a molecule, not as a reason to break a rule.

## Topology basics
- Martini uses `nrexcl = 1`: **only directly bonded pairs are excluded**. 1-3 and 1-4 pairs still feel
  full LJ and Coulomb. A 1-3 pair sitting near its LJ minimum (~0.45–0.55 nm for S/T beads) is pulled
  together unless a bond, constraint, or `[ exclusions ]` entry covers it. This is the most common
  cause of CG geometry that comes out too compact.
- Shaker writes `nrexcl = 1`. Explicit `[ exclusions ]` are a last resort: none in the first
  iterations, and later only sparingly, when a bond/constraint can't fix the problem. Justify each one.
  Exceptions: the exclusions within a rigid unit (see "Rigid and fused systems") and between the
  fragments of a divide-and-conquer construction belong to those constructions and go in from
  iteration 1.
- Bead order in `[ atoms ]` follows the mapping dict. All itp indices refer to it.
- It is often beneficial to introduce bonded terms gradually and systematically, instead of all at
  once. This is particularly important for angles/dihedrals, to avoid introducing redundant or
  unnecessary terms that are already well captured by the non-bonded interactions. Iteration 1 uses
  bonds/constraints only. After it, measure the angles and dihedrals in AA and CG. Iteration 2 adds the
  obvious angles; from iteration 3 on, add more complex angles and dihedrals, only where the CG run
  shows they are needed.
  Exceptions, built in full in iteration 1 because nothing else holds them together: a rigid unit,
  with a hinge's improper (see "Rigid and fused systems"), and a divide-and-conquer link, with its
  angles and its torsion dihedral (see "Rigid fragments joined by a rotatable bond").

## Bonds and constraints
- Derive r0 and k from the mapped AA distribution (Boltzmann inversion, k = kT/σ²). Shaker does this
  from 0.2 Å histograms, so r0 can be off by ~0.03 Å for sharp distributions. Check the CG result
  rather than trusting the estimate.
- Use constraints for very stiff distances (k above ~25 000 kJ mol⁻¹ nm⁻²), typically aromatic ring
  triangles. Constraint triangles are fine with the default LINCS settings. Avoid very obtuse triangles.
- Don't over-constrain. A pair becomes a constraint only by the k threshold above, ring or not; all
  other pairs stay harmonic bonds. The one exception is the frame of a rigid unit (see "Rigid and
  fused systems"), whose pairs are constraints by construction. Never build a constraint network that
  fixes the same geometry twice (it becomes rigid or singular).
- Maximum number of constraints coming out of a bead is 4. The 5th will lead to a crash.
- Never split the molecule. In every iteration, all beads stay connected through bonds, constraints and
  virtual sites (a site counts as connected to its frame). Angles, dihedrals and exclusions don't count.
- Avoid scaling bond lengths to improve SASA. Goal is to match bonded distribution.

## Angles
- Harmonic angles (GROMACS type 1, as written by Shaker) or cosine-harmonic are both fine for θ0 up
  to ~140°.
- **Near-linear angles** (reaching ~180°) are fine on their own: a stiff type-1 harmonic angle, up to
  the k cap, holds them. Prefer that to a 1-3 bond: near 180° a 1-3 distance barely changes with the
  angle. The problem is a dihedral running through such an angle, which becomes singular at 180°. For
  that, use **restricted bending, type 10**, on the angle, which diverges at 180° and so protects the
  dihedral [Bulacu 2013], or choose a different angle or quadruplet that stays further from 180°.
- Cap k_θ at ~250 kJ mol⁻¹ rad⁻² for stability at a 20 fs time step (Shaker's default cap).
- Angles inside a constraint triangle are redundant. Don't add them.
- **Non-obvious angles (iteration 3 onward).** Skip-bead angles (see "Terms off the bonded frame"), or
  a second angle aimed at a region an existing angle already targets, when the first alone doesn't pin
  the shape. Neither belongs in iterations 1–2.
- Use a bond/constraint for a close non-neighbour pair only when it closes a ring triangle or no angle
  can hold it. Otherwise list the pair as a comparison target and handle it with an angle in iteration 2,
  or from iteration 3 if that angle is multimodal.
  An angle doesn't remove the pair from LJ; it has to push against it with a capped k. "No angle can
  hold it" means: the angle was added and the pair is still ✗ or `mean-off` in the next run, or the
  estimator capped that angle's k (`capped from k=…` comment).

## Dihedrals
- **No dihedral without its angles.** A dihedral i-j-k-l may only be added once both i-j-k and j-k-l
  are defined. This applies to proper and improper dihedrals alike. The only exception: an angle may
  be replaced by a bond/constraint between its outer beads (i-k for i-j-k, j-l for j-k-l). Together
  with the two existing bonds, that 1-3 bond forms a triangle that fixes the angle. Nothing else counts.
- **Impropers** (type 2, harmonic) keep substituents in the plane of a ring and hold rings planar.
  For |ξ0| ≈ 180°, use Shaker's estimator, which handles the wrap-around.
- **Proper dihedrals** (type 9/1) only when the AA torsion has clear minima: one or more clear peaks in
  its distribution, each with a circular sd below ~40–60° (`describe_distribution` lists the peaks with
  their sd). Don't judge by the sd of the whole torsion: two sharp peaks far apart make it large, but
  they are clear minima. Flat or nearly flat torsions need no term, and adding one only risks instability.
- Never put a proper dihedral across an angle that can approach 180°. Use type 10 on those angles, or
  combined bending-torsion (type 11), or pick another quadruplet. [Bulacu 2013]
- An out-of-plane preference often comes out of two angles alone. Check before adding a dihedral.
- For a rotation between two rigid parts, try quadruplets from both ends (para beads, far side of a
  ring). Pick the sharpest one whose two angles stay < 140°. Don't reject a degree of freedom because
  its obvious quadruplet crosses a near-linear angle; look for another.

## Terms off the bonded frame
Angles and dihedrals don't have to follow the chain of bonded neighbours; they can skip beads. These
are non-obvious terms: never in iterations 1–2, only from iteration 3 onward.
- **Angles: common, but use them strategically.** A skip-bead angle is worth it when the chain angles
  for the same geometry are broad, multimodal or near-linear while the skip-bead one is sharp and
  unimodal. Use it instead of those chain angles, not on top of them.
- **Dihedrals: less common, because of stability.** Use a skip-bead dihedral mainly to set the relative
  plane of two rigid parts, when no chain quadruplet does it cleanly. "No dihedral without its angles"
  applies to its own angles, and both should stay < 140°.
- **Redundancy:** a skip-bead term and a chain term on the same degree of freedom fight each other and
  hurt stability. Pick one.
- Candidates are measured like any other term with `measure_bonded_terms`, on the mapped AA and the CG
  trajectory, and judged by the same tests (sd, unimodal, near-linear, flat).

## Rigid and fused systems
- Fused rings or larger rigid groups (more than 3 beads in one rigid unit): a constrained frame plus
  **virtual sites** for the rest, instead of a network of constraints that LINCS struggles to satisfy.
  [Alessandri 2022]
- A fused unit is two or more 3-bead rings from `bead_neighbours` that share an **edge or a vertex**,
  where every pair distance within the unit is sharp in AA (sd ≲ 0.1 Å, roughly k ≳ 20 000). A
  borderline unit, whose largest pair sd is between 0.10 and 0.15 Å, still counts; say so in the
  report. Rings that share beads but aren't rigid (any pair with sd > 0.15 Å) don't count. Build a
  fused unit in iteration 1, starting with `align_mol_to_single_traj`, as a **hinge** [Alessandri 2022]:
  - 4 frame beads forming two triangles that share a **diagonal** of the four, so the triangles sit
    side by side rather than overlapping (`vsite_frames` marks these hinges `diagonal` and lists them
    first). Its five frame pairs (the four sides and that diagonal; the other diagonal stays free) are
    constraints, written by `generate_virtual_sitesN(..., include_constraints=True)`;
  - every other unit bead as a `virtual_sitesn` site of the four;
  - an improper over the four beads to keep the hinge flat (estimated from AA; check the fold in the
    comparison);
  - the sites' mass added in equal shares to the frame beads, which keep their own
    (`mass_split="equal"`), and exclusions between all the beads of the unit (the generator writes
    them).

  The hinge is the default because it isn't fully rigid. Its one soft mode (the fold) acts as a shock
  absorber, whereas in a fully rigid body a push at one end becomes a large displacement at the other.
  Use a constrained 3-bead triangle with every other bead as `virtual_sites3`
  (`generate_virtual_sites3`) only when no hinge is buildable (some bead lies outside or out of the
  plane of every 4-bead frame), and say so in the report. Never constrain all triangles plus cross
  pairs.
- GROMACS can't constrain a virtual site: grompp stops ("virtual sites involved in constraints").
  A bond from a real bead to a site stays a bond, even with k above the constraint threshold
  (Shaker's estimator then caps k at the threshold). Bonds, angles and dihedrals through a site
  are fine.
- The frame and the sites fix the unit's own geometry. Between unit beads, use only the frame's own
  terms (its constraints and a hinge's improper): no other bonds, and no angles or dihedrals entirely
  within the unit (as with angles inside a constraint triangle). Terms between unit beads and beads
  outside the unit are ordinary terms. After iteration 1, don't change the frame's constraints, the
  sites, their masses or the unit's exclusions; a hinge's improper can be refined like any other term.
- **Large rigid cores** (steroid-like, e.g. cholesterol). Only for cores that are rigid in AA: every pair
  distance within the core is sharp (sd ≲ 0.1 Å, none > 0.15 Å). If any pair flexes (puckering,
  hinge motion), this doesn't apply; parameterize those beads with ordinary terms. In a rigid core,
  everything except the flexible parts (e.g. the alkyl tail) is one rigid unit; the thresholds apply
  to every pair in it (`shaker.rigid_units(..., beads=[...])` measures a candidate core). Build it like
  a fused unit: a hinge if one is buildable, otherwise one constrained 3-bead triangle with every other
  core bead as `virtual_sites3` (say so in the report). The flexible parts stay real beads with
  ordinary bonds and angles. Pick a triangle so that:
  - most other core beads fall within its borders (projected onto its plane), so their positions are
    interpolated from the frame rather than extrapolated;
  - it is as close to equilateral as possible;
  - its sides are sharp in AA;
  - the worst-case `generate_virtual_sites3` reconstruction error is small.

  If it doesn't cost the criteria above, include the bead the flexible part attaches to, so it hangs
  off a frame bead.
- There is no limit on how far a frame may misplace its sites (the reconstruction error): use the best
  frame by the criteria above, and give its worst site's error over the AA in the report.
- `generate_virtual_sitesN` places each site as a weighted average of the frame beads, so it only works
  for sites inside the frame. If it fails the reconstruction check for a site, use
  `generate_virtual_sites3` with a 3-bead frame, which can also place sites outside or out of the plane.

## Rigid fragments joined by a rotatable bond ("divide and conquer")
Two or more rigid planar fragments (each a ring or a fused unit) joined by a single rotatable bond,
whose relative torsion has to be controlled, as in linked aromatic rings. [Alessandri 2022]
- It needs a **dummy site** at the centre of each fragment: a bead of type U, a virtual site with no
  interactions and no mass. The mapping decides. `bead_neighbours` lists the dummies with their frames
  (the beads each shares atoms with) and, in `dummy_links`, the link between two dummies' frames,
  which it leaves out of the neighbours. Don't add or remove dummies: the mapping is the user's. If
  two rigid fragments are joined by a rotatable bond and the mapping has no dummies, build them with
  ordinary terms and say in the report that this construction would need them.
- **Check that the dummies fit before building anything.** This construction takes one dummy per
  fragment, at its centre: each dummy's frame is exactly the beads of one fragment (a 3-bead ring in
  `rings`, or a unit from `rigid_units`), and no bead is in two dummies' frames. Any other dummy needs
  a construction these rules don't cover. One example is a dummy on the linking atom of ring systems
  joined through an sp² carbon, the paper's "molecular turn": there the rotation axis runs through one
  ring system's centre and that atom, not through both centres [Alessandri 2022]. Then **stop before
  any bonded work and tell the user**. The dummies can't be dropped (the mapping is the user's), and
  they can't be left out of every construction either, because GROMACS refuses a massless particle
  that isn't a virtual site. The user can give a mapping without dummies (the rule above then
  applies) or build the construction by hand.
- Build each fragment on its own: a 3-bead ring as a triangle (constraints by the threshold, as usual),
  a fused unit as a hinge (above).
- Build each dummy as a `virtual_sitesn` site of its frame (`generate_virtual_sitesN` with the dummy's
  frame, the frame plus the dummy as selection, no exclusions, no mass split). It keeps mass 0.
- Join the fragments **only through their dummies**, all in iteration 1. With the exclusions below
  nothing else holds the fragments together, so there is nothing to stage:
  - a bond between the two dummies (never a constraint: both are virtual sites);
  - one angle per fragment at its linking bead (that fragment's bead in the `dummy_links` entry): from
    the fragment bead that makes it closest to linear, through the linking bead, to the other
    fragment's dummy (from the paper's published topology; its text doesn't mention them);
  - a proper dihedral i–Dᵢ–Dⱼ–j for the torsion if the AA torsion has clear minima (as for any proper
    dihedral), with i and j the beads of the two fragments furthest off the dummy–dummy axis (angle
    i–Dᵢ–Dⱼ closest to 90°). Its two angles, i–Dᵢ–Dⱼ and Dᵢ–Dⱼ–j, go in with it, as for any dihedral.
    This is our addition to the paper's construction. The linking angles don't replace them:
    with the linking angles alone, the other dummy can swing around the linking bead, which opens the
    torsion's angles towards 180°;
  - exclusions between every bead of one fragment and every bead of the other. The dihedral alone
    then sets the torsion, and its AA profile needs no correction for non-bonded interactions between
    the fragments.

  Two kinds of link term wait, as they would in any molecule: a borderline torsion (its widest peak
  has a circular sd of 40–60°) until iteration 4 (iteration 3 if nothing else is left to change),
  with a reason, and a linking angle or torsion angle with several peaks until iteration 3 (see
  "Multimodal distributions"). The torsion dihedral and its
  two angles go in together, so if one of them waits, all three do. Until then they are comparison
  targets. A torsion with several sharp peaks doesn't wait: those are clear minima, and a proper
  dihedral can fit them.

  Iteration 1 has no other bonds, angles or dihedrals between beads of the two fragments.
- **After iteration 1, decide whether the link needs another term.** Compare it in AA and CG: its terms,
  the position of each dummy relative to the other fragment's plane, and a few pairs between the
  fragments. If something is missing, choose the term by the general rules, as for any molecule. Report
  the decision and the numbers behind it.

## Multimodal distributions
A single harmonic term can't reproduce a distribution with several peaks. For a multimodal angle or
distance, go through these in order (never before iteration 3, not even for an angle that spans a
distorted close pair):
1. **Leave it free** if the CG run already shows the peaks roughly right from bonds and non-bonded
   interactions.
2. **Look for a unimodal coordinate for the same degree of freedom.** A multimodal term is often the
   projection of a unimodal one. Measure the other triplets on the same end bead and an out-of-plane
   improper with `measure_bonded_terms`, and use the sharpest.
3. **Peaks close together:** one harmonic term matched on mean and sd (what the estimator does; it
   gives a broad, weak well).
4. **Peaks far apart, no unimodal alternative:** still match mean and sd, keep k weak, and report that
   its overlap stays low by construction. Don't chase its overlap.

A multimodal **dihedral** is different. When its peaks are sharp they are clear minima, and a proper
dihedral with several terms can fit them, so it goes in like any torsion (from iteration 3, its angles
first) and its overlap counts. Judge it by its overlap only: the mean of two peaks says nothing. A
dihedral with one of its own angles near-linear (mean > 150° or p99 > 170° in AA) isn't a torsion,
whatever its shape: its value comes from small deviations from a straight line. Leave it out of the
criteria, and judge the motion by another quadruplet.

Do not use tabulated potentials.

## Refinement heuristics
- **Mean offset**: shift the reference value by the observed offset, in the opposite direction. Keep k.
- **Width mismatch**: k_new = k_old · (σ_CG/σ_AA)².
- **Everything too compact**: look for close 1-3 pairs before tuning anything else. Cover them with an
  angle first, then a bond/constraint if the angle can't hold them. Exclusions only as a last resort.
- Change one thing at a time where possible. Always check emergent observables (end-to-end distances,
  unparameterized dihedrals, SASA), not just the terms you fitted.

## Validation targets
- SASA ideally within ±5 % of AA (computed with Martini bead radii) [Alessandri 2022], at most 10 %.
  Within 10 % is acceptable only when no further bonded change improves SASA while following the
  other rules. If the **mapped** model (before any bonded term) is already beyond 10 %, the mapping
  needs revising; bonded terms can't fix it.
- A stable 200 ns run at dt = 20 fs with no LINCS warnings.
- Overlap coefficient ≥ 0.65 for unimodal terms (Shaker's ⚠ or better; ✓ is ≥ 0.80). Terms entirely
  inside a rigid unit built with virtual sites don't count, except a hinge's improper, nor do angles
  inside a triangle of three constraints; report the ones that miss the target.
- Mean intra-molecular distance overlap (overlap matrix, all bead pairs) ≥ 0.50 is the normally
  tolerated minimum. Higher is better.

## Sources
- Souza P.C.T. et al., "Martini 3: a general purpose force field for coarse-grained molecular
  dynamics", *Nat. Methods* 18, 382–388 (2021). doi:10.1038/s41592-021-01098-3
- Alessandri R. et al., "Martini 3 coarse-grained force field: small molecules",
  *Adv. Theory Simul.* 5, 2100391 (2022). doi:10.1002/adts.202100391
- Bulacu M. et al., "Improved angle potentials for coarse-grained molecular dynamics simulations",
  *J. Chem. Theory Comput.* 9, 3282–3292 (2013). doi:10.1021/ct400219n
