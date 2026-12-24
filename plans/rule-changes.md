# Rule changes

Log required by the over-fitting guard (roadmap 7b, step 4). Each entry gives what changed, the general
justification (step 1), the test-set check (step 2), the hold-out check (step 3) and a before/after table.
Reference topologies are comparison points, not targets (M4); where they and the rules disagree, the
rules win (M5).

## RC1. Rigid units follow the paper's hinge (2026-12-08, M22)

**What changed** (`martini_rules.md` "Rigid and fused systems", `SKILL.md` iteration-1 exception,
`shaker/vsites.py`):

| | before | after |
|---|---|---|
| default construction | hinge or triangle, whichever scored best | hinge; a rigid 3-bead triangle only when no hinge is buildable, said in the report |
| which hinge | lowest reconstruction error, then smallest largest frame-pair sd | buildable hinges whose two triangles share a diagonal first (`vsite_frames` order), then error and frame-pair sds |
| hinge frame pairs | constraint only if the estimator's k > 25 000 | the five pairs (four sides, the shared diagonal) are constraints by construction, written by `generate_virtual_sitesN(..., include_constraints=True)` |
| masses | the unit's total spread equally over the frame beads | each frame bead keeps its own mass plus an equal share of the sites' (`mass_split="equal"`) |
| large rigid cores | one triangle | a hinge if one is buildable, else one triangle |

**Why** (Martini literature, physics). Alessandri et al. 2022, Construction 1 (naphthalene): four frame
beads in two triangles sharing a diagonal, five constraints, an improper over the four vertices, the
site's mass "evenly added to the masses of the constructing particles", exclusions within the unit.
The paper recommends this nonrigid model over a three-bead rigid body: in a rigid body a torque at one
end becomes a large displacement at the other, whereas the hinge's fold acts as a shock absorber. A
frame pair left as a bond (LTRP SC1-SC4, k 22 792, just under the threshold) makes the frame softer
than the construction intends.

**Test set** (7b-2). 1MNA, GPC and TPP have no fused unit and no dummy bead (`bead_neighbours` +
`rigid_units`: one 3-bead ring each in 1MNA and TPP, none in GPC), so their stage choices and outputs
can't change. LTRP is the virtual-site test molecule (below).

**Hold-out** (7b-3). SPER, CIT and GSH have no rings (chemistry only; their data were not opened), so no
rigid unit: unaffected.

**Before/after.** Iteration 1, 200 ns, shipped MDPs.

LTRP (`vsites/ltrp/build` vs `build_v2`, outside the repo):

| | before (roadmap 7a3) | after |
|---|---|---|
| frame | SC1 [SC2 SC4] SC5, shared edge a side | SC1 [SC2 SC5] SC4, shared edge a diagonal |
| frame pairs | 4 constraints + SC1-SC4 bond (k 22 792) | 5 constraints |
| improper (fold) | −0.35°, k 225 | 179.52°, k 155 |
| masses | 45 on each frame bead | 45 (all T beads: same) |
| run | all stages ✓ | all stages ✓ |
| unit pairs ✓ / fold | 10/10, fold OC 0.96 | 8 ✓, SC1-SC4 ⚠ (OC 0.76), SC1-SC5 ✗ (OC 0.52); fold ✓ (OC 0.95) |
| SASA, mean overlap, bonded ✓/⚠/✗ | 108.0 % ⚠, 0.73, 13/13/20 | 108.0 % ⚠, 0.71, 11/14/21 |

**LTRP got worse (7b-2 not met).** Its floppiest unit pair, SC1-SC5 (AA sd 0.15 Å, the reason the unit
is `borderline`), is a *side* of the four frame beads. Every diagonal hinge constrains all four sides,
so the new frame holds SC1-SC5 at a CG sd of 0.02 Å; only the old side-sharing hinge left it free.
For comparison only (M4): the paper's own LTRP itp makes the same choice as the new rule (SC1-SC4
free, SC1-SC5 constrained).

**Decision (M23, 2026-12-15): keep the paper's workflow.** Every unit gets the paper's diagonal hinge,
and the LTRP regression is accepted. Not taken: ranking first by the sharpness of the constrained
pairs and using the diagonal only to break ties (within ~0.01 Å). That would have left SC1-SC5 free
in LTRP (largest constrained sd 0.084 Å instead of 0.140 Å) and kept NAPH's diagonal hinge (its
largest sds differ by 0.002 Å). Figure: `/local/pcardona/shaker_agent_work/vsites/figures/hinge_options.png`.

NAPH (new for this construction; `strategies/NAPH`, outside the repo; AA: our OPLS-AA/LigParGen run,
200 ns, 2501 frames; mapping from the paper's index file). After = full data (the first 5.1 ns gave the
mirror-image hinge R2 [R1 R5] R4 and the same results). Before = the old order applied to
the same `vsite_frames` scores (all six buildable hinges have the same error, so the frame-pair sd decides):

| | before | after |
|---|---|---|
| frame | R1 [R2 R5] R4: shares the long side R2-R5, constrains both diagonals, leaves the long side R1-R4 free | R1 [R2 R4] R5: shares the diagonal R2-R4, leaves the other diagonal R1-R5 free |
| constraints | by the k threshold (all five above 25 000 here) | the five frame pairs by construction |
| masses | 45 on each frame bead | 45 on each frame bead, site 0 (all T beads: same) |
| run | not run | all stages ✓ (min, 10 ns rel, 200 ns prod) |
| unit pairs / fold | | 10/10 ✓ (OC 0.92–0.98); fold ✓ (AA −179.9 ± 5.2°, CG −179.8 ± 6.0°, OC 0.92) |
| SASA, mean overlap, bonded ✓/⚠/✗ | | 102.4 % ✓, 0.96, 11/0/0, no `mean-off` (the partial data had two, from sub-bin sds, O8) |

For comparison only (M4): the paper's NAPH.itp has the same five constrained pairs, the same free
diagonal, the same masses (45, site 0) and exclusions; its improper (k 200) is written over the free
diagonal, ours (k 250, capped from 298) over the shared one; its site is the plain centre of geometry,
ours fitted weights 0.25 ± 0.002.

**500 ns check (2026-12-09).** NAPH and 2T rebuilt from 500 ns AA runs (frames every 160 ps, 3126
frames; 200 ps is not reachable from 80 ps output) give the same constructions and results: NAPH every
pair and the fold ✓, SASA 102.4 %, overlap 0.96; 2T as in its 200 ns column below (overlap 0.78,
SASA 100.4 %, 19/10/12; torsion and impropers ✓, linking angles still capped). 2T's AA torsion still
never leaves anti (zero crossings in 500 ns).

## RC2. Rigid fragments joined by a rotatable bond: divide and conquer (2026-12-08, M22)

*Changed by RC4 (2026-12-15) and RC5 (2026-12-16): no impropers, and the torsion gets its own two angles.
The text below describes the rule as it was.*

**What changed.** New `martini_rules.md` section and `SKILL.md` iteration-1 exception;
`bead_neighbours` returns `dummies` (beads of type U with the beads they share atoms with) and
`dummy_links` (links between two dummies' frames, left out of the neighbours); a type-U bead is
written with mass 0. Each dummy is a `virtual_sitesn` site of its frame (no exclusions, no mass
split). The fragments are joined only through their dummies, all in iteration 1: a dummy–dummy bond,
one angle per fragment at its linking bead (the frame bead that makes it closest to linear), one
improper per fragment keeping the other fragment's dummy in its plane (p–x–a–Dⱼ, on the angle x–a–Dⱼ),
a proper dihedral i–Dᵢ–Dⱼ–j if the AA torsion is not `flat` (i, j the frame beads furthest off the
dummy–dummy axis, angle closest to 90°) and exclusions between every bead of the two fragments. Three
exceptions follow and are written into the rules: exclusions from iteration 1, angles, impropers and
the dihedral in iteration 1, and the dihedral without angles of its own.

Before: a type-U bead was an ordinary bead. It shared atoms with every bead of its ring, so
`bead_neighbours` made it their neighbour and took its mass from the type (24).

**Why** (Martini literature, numerical stability). Alessandri et al. 2022, Construction 2
(2,2′-bithiophene): dummy sites at the rings' centres of geometry, a harmonic bond between them, the
dihedral i–Dᵢ–Dⱼ–j ("it is convenient to take the beads describing the sulfur atoms"), exclusions
between the two rings so that the dihedral alone sets the torsion. By construction this dihedral avoids
the bead collinearities that make chain dihedrals unstable (Bulacu et al. 2013, dummy-assisted
dihedral). The angles i–Dᵢ–Dⱼ and Dᵢ–Dⱼ–j are held by the rigid fragments, the angles at the linking
beads and the impropers, which is why the dihedral needs no angles of its own.

The impropers were added after the first 2T test (below). Two rigid fragments have six relative
degrees of freedom, and the AA link leaves one soft (the torsion). The bond, the two angles and the
dihedral fix four. An angle at the linking bead holds the other dummy on a cone around the x–a axis
but not on a point of it, unless the angle is close to 180°. The paper's 2T uses 160°, taken with its
other link terms from the Martini polythiophene model (its itp cites doi:10.1021/jacs.6b11717), while
2T's own mapped geometry gives 139° (the paper's 2T.gro: 138.9°). For rings linked through an sp²
carbon (Construction 3) the paper adds "an improper dihedral potential to keep the … CG beads in plane
with the virtual dummy site", one per ring system: the same term. With it the torsion is the only free
motion, as in AA. Its angles are p–x–a (held by the fragment) and x–a–Dⱼ (the linking angle), so it
needs no exception to the dihedral rule.

**Test set / hold-out.** No test-set or hold-out molecule has a type-U bead: unaffected.

**Before/after.** 2T (new for this construction; `strategies/2T`, outside the repo; AA: our
OPLS-AA/LigParGen run, 200 ns, 2501 frames; mapping from the paper's index file, whose dummies are the
centres of the ring heavy atoms). Iteration 1, 200 ns, shipped MDPs. The first two columns used the
first 5.6 ns (71 frames), the last the full run.

| | without the impropers (5.6 ns) | with the impropers (5.6 ns) | with the impropers (200 ns) |
|---|---|---|
| terms | bond U4-U8 0.406 nm (k 25 000, capped from 37 422); angles R2-R3-U8 139.0°, R7-R6-U4 139.3° (k 250, capped); dihedral S1-U4-U8-S5 (type 9, 5 terms); ring constraints; exclusions 1/2/3 × 5/6/7 | same, plus impropers S1-R2-R3-U8 2.3° (k 68) and S5-R7-R6-U4 1.9° (k 75); the two angles become type 10 (38 % / 41 % at ≥ 140°) | same terms; bond 0.405 nm (capped from 31 646), angles 139.2° (capped from ~1 450), impropers −0.2° / 0.0° (k 71), dihedral k 4.1/3.6/2.8/1.8/0.5 |
| run | all stages ✓, no LINCS warnings | all stages ✓ | all stages ✓ |
| out-of-plane S1-R2-R3-U8 | AA 2.3 ± 11.0°, CG flat (171 ± 103°) ✗ | CG 2.1 ± 11.1° ⚠ | AA −0.2 ± 10.7°, CG −0.1 ± 10.9° ✓ (OC 0.95) |
| torsion's angles S1-U4-U8 / U4-U8-S5 | AA 76.9 ± 1.9°, CG 105.7 ± 22.3° ✗ | CG 73.2 ± 5.6° ✗ | AA 76.8 ± 2.0°, CG 73.2 ± 5.5° ✗ `mean-off` (below 140° ✓) |
| angles at the linking beads | CG 138.4 ± 5.9° ✗ | CG 137.1 ± 6.0° ✗ | AA 139.2 ± 2.4°, CG 137.3 ± 6.0° ✗ (k capped at 250) |
| torsion S1-U4-U8-S5 | AA −180.0 ± 10.0°, CG 179.3 ± 78.5° ✗ | CG 178.8 ± 76.7° ✗ | AA −180.0 ± 10.7°, CG −179.9 ± 20.6° ✓ (OC 0.95) |
| cross-fragment pairs | 9/9 ✗ (R3-R6 1.03 Å too close, S1-S5 0.89 Å too far) | 1 ✓, 3 ⚠, 5 ✗ | 1 ✓, 4 ⚠, 4 ✗ (largest Δ 0.16 Å) |
| SASA, mean overlap, bonded ✓/⚠/✗ | 102.5 % ✓, 0.54, 15/2/22 | 100.8 % ✓, 0.75, 16/11/14 | 100.5 % ✓, 0.78, 19/10/12 |

What is left on 2T comes from the angle cap: the linking angles are 2.5× wider in CG than in AA, and
that width reaches the torsion's angles and the cross-fragment pairs. The cap is a hard limit, so later
iterations can shift the means (CG 1.9° low) but not narrow them. The AA reference never leaves the
anti basin in 200 ns (|S-C-C-S| 159–179°, zero syn/anti crossings, halves overlap 0.97), unlike real
bithiophene, which also populates syn-gauche: the CG torsion inherits that.

For comparison only (M4): the paper's 2T.itp has the same dummies, bond, angle triplets, torsion
quadruplet and exclusions, no impropers, and its link values from the polythiophene model (0.380 nm,
k 50 000; 160°, k 180; dihedral k 1.8 and −9.5).

## RC3. Dummies that don't fit divide and conquer: stop (2026-12-15, M22)

**What changed** (`martini_rules.md` divide-and-conquer section, `SKILL.md` survey notes and
iteration-1 exception). Before building divide and conquer, the agent checks that each dummy's frame is
exactly the beads of one fragment (a 3-bead ring in `rings` or a unit from `rigid_units`) and that no
bead is in two dummies' frames. If not, it stops before any bonded work and tells the user. Before: every
dummy was taken to be at a fragment's centre.

**Why** (Martini literature, GROMACS). Divide and conquer puts the rotation axis through the two
fragments' centres (Alessandri et al. 2022, Construction 2). For ring systems linked through an sp²
carbon the paper adds a third dummy on that carbon, because the axis runs through one ring system's
centre and the linking atom (Construction 3, "molecular turn"). Building such a mapping as divide and
conquer would put the axis in the wrong place. The dummies can't be dropped (the mapping is the user's)
or left without a construction (GROMACS refuses a massless particle that isn't a virtual site), so
stopping is the only safe outcome until Construction 3 is built (O11).

**Test set / hold-out.** Only 2T has dummies: U4 is built from S1 R2 R3 and U8 from S5 R6 R7, each
exactly one of its bead rings, with no bead shared, so it passes and is unchanged. 1MNA, GPC, TPP, NAPH,
LTRP and the hold-out molecules have no type-U bead and are unaffected. No runs were needed, because
nothing that was built before changes.

A dummy at the centre of a fused unit of more than 4 beads passes this guard, but `generate_virtual_sitesN`
refuses a frame of more than 4 beads, so iteration 1 stops with an error instead (O12).

## RC4. Divide and conquer as in the paper; impropers are the agent's decision (2026-12-15, M24)

*Changed by RC5 (2026-12-16): the torsion gets its own two angles, and the impropers are no longer named
as a candidate. The text below describes the rule as it was.*

**What changed** (`martini_rules.md` divide-and-conquer section, `SKILL.md` iterations 1 and 2 and the
comparison step, `agentic_notebook.ipynb` estimator cell). Replaces part of RC2. No Shaker code changed.

| | before (RC2) | after |
|---|---|---|
| iteration 1, between the fragments | dummy–dummy bond, two linking angles, two impropers, torsion dihedral, exclusions | the same without the impropers: the terms of the paper's 2T |
| impropers p–x–a–Dⱼ | always | a candidate; the agent decides from iteration 1's AA/CG comparison and reports why |
| earliest iteration for them | 1 | 2, before other dihedrals: their angles are already in |
| comparison targets | the construction's terms, the torsion's angles, cross-fragment pairs | also the out-of-plane dihedrals p–x–a–Dⱼ, which the survey doesn't list |

**Why** (Martini literature, user decision). Construction 2 in Alessandri et al. 2022 has no impropers,
in its text or in the 2T topology; RC2 took them from Construction 3. Terms are otherwise added only where
the CG run shows they are needed, and whether an improper is needed is already a model judgment (R23).
The linking angles stay in iteration 1: the paper's text doesn't mention them, but its 2T topology has them.
Values still come from AA (M4).

**Test set / hold-out.** Only 2T has dummies; every other molecule is unaffected.

**Before/after.** 2T, iteration 1 from the 500 ns AA data (same mapped trajectory), 200 ns CG, shipped MDPs
(`strategies/2T/iter1_500` and `iter1_500_strict`, outside the repo). The only differences are the two
impropers and, with them, type 10 instead of type 1 on the linking angles. Run 2026-12-16.

| | AA | before: with impropers | after: Construction 2 only |
|---|---|---|---|
| run | | all stages ✓, no LINCS warnings | all stages ✓, no LINCS warnings |
| torsion S1-U4-U8-S5 | 179.9 ± 11.1° | 179.9 ± 19.3° ✓ (OC 0.95) | 180.0 ± 19.9° ✓ (OC 0.95) |
| out-of-plane S1-R2-R3-U8 / S5-R7-R6-U4 | 0 ± 11° | 0 ± 11° ✓ (OC 0.96) | flat, sd 102° ✗ |
| torsion's angles | 76.8 ± 2.0° | 73 ± 6°, max 91° ✗ | 106 ± 22°, max 147°, 0.9 % of frames ≥ 140° ✗ |
| linking angles | 139.2 ± 2.4° | 137.2 ± 6.0° ✗ | 138.6 ± 5.9° ✗ |
| cross-fragment pairs ✓/⚠/✗ | | 1/4/4 | 0/0/9 |
| SASA, mean overlap, bonded ✓/⚠/✗ | | 100.4 % ✓, 0.78, 19/10/12 | 102.3 % ✓, 0.54, 16/2/23 |

Same picture as the 5.6 ns test in RC2.

## RC5. Divide and conquer: the torsion gets its own angles (2026-12-16, M25)

**What changed** (`martini_rules.md` dihedral rule and divide-and-conquer section, `SKILL.md` iteration 1,
step 5 and the comparison step, `agentic_notebook.ipynb`). Replaces part of RC4. No Shaker code changed.

| | before (RC4) | after |
|---|---|---|
| torsion's angles i–Dᵢ–Dⱼ and Dᵢ–Dⱼ–j | no terms, an exception to "no dihedral without its angles" | go in with the torsion in iteration 1; the exception is removed, so the rule holds for every dihedral |
| after iteration 1 | impropers named as the candidate, from iteration 2 | no candidate named; the agent compares the link, including each dummy's out-of-plane position, and follows the general rules and stages |

**Why** (consistency, numerical stability; user decision). The paper's 2T defines neither angle and has no
1-3 bond replacing them, so this is our addition to Construction 2. The linking angle alone leaves the other
dummy on a circle around the linking bead, so the torsion's angle opens and closes as it swings. In 2T it
reached 147°. A geometric estimate (`strategies/geomcheck/torsion_angles.py`, outside the repo; it gives
103 ± 21° for 2T, the run 106 ± 22°) puts some other 3-bead rings above 160° for 10–20 % of the time,
where the dihedral becomes singular. Benzene-like rings stay below 140°. No unstable case was simulated. The
new angle isn't redundant with the linking angle: their cones have different axes, and together they close
most of the circle.

**Test set / hold-out.** Only 2T has dummies; every other molecule is unaffected.

**Before/after.** 2T, iteration 1 from the 500 ns AA data (same mapped trajectory), 200 ns CG, shipped MDPs
(`strategies/2T/iter1_500_strict`, `iter1_500_angles`, `iter1_500`, outside the repo). All stages ✓ and no LINCS
warnings in the three runs.

| | AA | RC4: no angles, no impropers | **RC5: torsion's angles** | RC2: impropers, no angles |
|---|---|---|---|---|
| torsion S1-U4-U8-S5 | 179.9 ± 11.1° | ± 19.9° ✓ | ± 18.4° ✓ (OC 0.94) | ± 19.3° ✓ |
| torsion's angles | 76.8 ± 2.0° | 106 ± 22°, max 147° ✗ | 77.8 ± 5.0°, max 98° ✗ (OC 0.58) | 73 ± 6°, max 91° ✗ `mean-off` |
| linking angles | 139.2 ± 2.4° | 138.6 ± 5.9° ✗ | 137.9 ± 5.1° ⚠ | 137.2 ± 6.0° ✗ |
| dummies out of plane | 0 ± 10.7° | flat ✗ | 0 ± 29° ✗ (OC 0.46) | 0 ± 10.8° ✓ |
| cross-fragment pairs ✓/⚠/✗ | | 0/0/9 | 3/5/1 | 1/4/4 |
| SASA, mean overlap, bonded ✓/⚠/✗ | | 102.3 %, 0.54, 16/2/23 | 100.9 %, 0.80, 19/15/7 | 100.4 %, 0.78, 19/10/12 |

Left over: the torsion's angles are centred but 2.5× too wide, because their k is capped (250 against about
2 100). The dummies swing about 2.7× more out of plane than in AA, which the agent has to judge after iteration 1.

## RC6. A torsion is judged by its peaks, not its overall spread (2026-12-16, M26)

**What changed** (`martini_rules.md` dihedral rule; R24, S05 and S08 in `rule-classification.md`; Phase 0 harness:
`extras.py`, `build_fixtures.py`, the fixtures' dihedral tags, `scenarios.py`, `D3_raw.md`). No Shaker code
changed.

| | before | after |
|---|---|---|
| clear minima (proper dihedral allowed) | circular sd of the whole torsion below ~40–60° | one or more clear peaks, each with a circular sd below ~40–60° |
| `flat` (no proper dihedral) | whole-torsion sd > 60° | no clear peak (`describe_distribution`'s `flat`), or the widest peak has sd > 60° |
| `sharp` / `borderline` | whole-torsion sd < 40° / 40–60° | widest peak's sd < 40° / 40–60° |
| `stiff_enough` dihedral, a candidate from iteration 3 (S08) | whole-torsion sd ≤ 40° | not `flat`, and widest peak's sd ≤ 40° |

**Why** (failure mode seen on more than one molecule). Two sharp peaks far apart give a large overall sd,
so the old test called them flat although the torsion has clear minima, which is what the rule asks for.
`SKILL.md` already defined `flat` as "no clear peak", so the two files disagreed.

**Test set.** AA torsions of 1MNA, GPC and TPP (`describe_distribution`, `flat_check/recheck.py`, outside the
repo). The others (1MNA D01, D03, D04; GPC D01, D02; TPP D05, D07) keep their tag.

| torsion | whole sd | peaks (sd) | before | after |
|---|---|---|---|---|
| 1MNA D02 AMD1-CO1-ARO1-ARO3 | 66° | −3° (37°), 177° (19°) | flat | sharp |
| TPP D01 PYR1-PYR2-PYR3-THA1 | 54° | −127° (14°), 127° (15°) | borderline | sharp |
| TPP D02 PYR1-PYR3-THA1-THA2 | 71° | −115° (19°), 115° (19°) | flat | sharp |
| TPP D03 PYR2-PYR1-PYR3-THA1 | 89° | −57° (40°), 57° (39°) | flat | sharp (at the limit) |
| TPP D04 PYR2-PYR3-THA1-THA2 | 86° | −3° (47°), 179° (31°) | flat | borderline |
| TPP D06 THA1-THA2-C1-P1 | 74° | −119° (29°), 121° (32°) | flat | sharp |

The five now `sharp` are also `stiff_enough`; TPP D04 isn't.

The change only allows more dihedrals; it adds none by itself. No CG runs were made, so its effect on a final
model hasn't been measured yet (7b, step 2). 2T's torsion has one peak (sd 11°) and is unaffected.

**Hold-out.** Not run, and its torsions weren't looked at. The change can affect which dihedrals are allowed
there, so it belongs in the hold-out run before Phase 5 (7b, step 3).

## RC7. Borderline rigid units and the reconstruction error (2026-12-16, M27)

**What changed** (`martini_rules.md` "Rigid and fused systems", `SKILL.md` iteration 1 and final report; X01 and
X02 in `rule-classification.md`). No Shaker code changed.

| | before | after |
|---|---|---|
| largest pair sd 0.10–0.15 Å | not covered by `martini_rules.md` (sharp is ≲ 0.1 Å, excluded is > 0.15 Å); `SKILL.md` counted it | counts, with a report note, in both files |
| a frame that misplaces its sites | no limit stated, nothing reported | no limit, stated; the worst site's error (p95 / max) goes in the report |

**Why** (user decision). (a) closes a gap between two thresholds. LTRP's unit falls in it (0.140 Å), and all its
unit pairs came out ✓ in iteration 1. (b) neither the rules nor the literature at hand gives a limit, so the error
is shown to the user instead.

**Test set / hold-out.** No model changes: the agent already built borderline units and never refused a frame.

## RC8. `mean-off` ignores shifts smaller than the bins resolve (2026-12-16, M30)

**What changed** (`shaker/plot.py` `_mean_off`, used by `compare_bonded` and the overlap matrix summary in
`shaker/overlap.py`; `shaker_reference.md`, `SKILL.md`, the notebook).

| | before | after |
|---|---|---|
| `mean-off` | abs(Δ mean) > AA sd | abs(Δ mean) > the larger of the AA sd and bin width / √12 (0.06 Å, 0.6° with the default bins) |

**Why** (numerical resolution, failure mode seen on more than one molecule). A distribution that fits in one bin
has a histogram sd near 0, so any shift was flagged, however small. The sd of a uniform bin, width / √12, is
the smallest spread a histogram can show. An open `mean-off` blocks stopping (C3), and these can't be fixed.

**Test set.** Existing CG runs, all bead pairs, plus the chain angles and dihedrals of 1MNA, GPC and TPP
(`flat_check/mean_off_check.py`, outside the repo). No ✓/⚠/✗ mark changes.

| run | `mean-off` before | after | no longer flagged |
|---|---|---|---|
| 1MNA bonds only / full | 9 / 3 | 9 / 3 | |
| GPC bonds only / full | 2 / 1 | 2 / 1 | |
| TPP bonds only / full | 19 / 10 | 19 / 10 | |
| LTRP `build` / `build_v2` | 6 / 5 | 5 / 5 | SC3-SC5 (OC 0.97, shift 0.004 Å) |
| NAPH | 0 | 0 | |
| 2T (RC5) | 2 | 0 | R2-U4, R7-U8 (OC 0.99, shifts ≤ 0.001 Å) |

**Hold-out.** Not run. The change can only remove flags on shifts below the bin resolution.

## RC9. A flat torsion is never `mean-off` (2026-12-16, M31)

**What changed** (`compare_bonded` in `shaker/plot.py`; `shaker_reference.md`, `SKILL.md`, the notebook).

| | before | after |
|---|---|---|
| dihedral with the `flat` flag in AA (`describe_distribution`) | `mean-off` if its circular mean shifts by more than the AA sd | never `mean-off`; judged by OC only |

**Why** (statistics, failure mode seen on more than one molecule). The circular mean of a nearly uniform
distribution is set by noise, so it can land anywhere, even when the CG distribution matches. A flat torsion
counts as unimodal, so the flag blocked stopping (C3), while R24 allows no proper dihedral to fix it.

**Test set.** The chain dihedrals of the ten runs in RC8, starting from its new test
(`flat_check/mean_off_flat_check.py`, outside the repo). No ✓/⚠/✗ mark changes. 1MNA, LTRP, NAPH and 2T have no
flat torsion and are unchanged.

| run | torsion (AA sd) | mark (OC) | shift of the mean |
|---|---|---|---|
| GPC bonds only | D01 NC3-C1-P1-ALC1 (100°) | ✓ (0.88) | +180° |
| GPC bonds only | D02 C1-P1-ALC1-ALC2 (97°) | ✓ (0.86) | +136° |
| GPC full | D01 | ⚠ (0.77) | +139° |
| TPP bonds only | D07 THA2-C1-P1-P2 (90°) | ⚠ (0.76) | −176° |
| TPP full | D07 | ✓ (0.83) | +161° |

None of the five is flagged any more. The Phase 0 fixtures are frozen and keep their old `mean_off` values; their
scenarios already treat these three torsions as multimodal, so exempt.

**Hold-out.** Not run. The change can only remove `mean-off` flags on flat torsions.

## RC10. Terms inside a built rigid unit don't count for stopping (2026-12-17, M32)

**What changed** (`SKILL.md` step 6; `martini_rules.md` "Rigid and fused systems" and "Validation targets"; the
notebook; roadmap 6b, C3).

| | before | after |
|---|---|---|
| unimodal term with every bead inside a unit built with virtual sites | must be ✓/⚠ and not `mean-off` | doesn't count; listed in the report if it fails |
| the hinge's improper | must be ✓/⚠ and not `mean-off` | same |
| frame constraints, sites, masses, the unit's exclusions | not stated | don't change after iteration 1 |

**Why** (the construction itself). A unit's own geometry gets only the frame's terms, so no allowed change can
correct a pair that fails there. The old criterion would have kept such a model from ever being accepted. How
the unit's beads sit relative to the rest of the molecule is still judged in full.

**Test set.** Existing iteration-1 runs. 1MNA, GPC, TPP and 2T have no fused unit, so nothing changes for them.

| run | terms inside the unit | failing before | still counted as failing |
|---|---|---|---|
| LTRP `build_v2` (current rules) | 11 | SC1-SC5 (OC 0.52, ✗) | none |
| NAPH | 11 | none | none |

LTRP still has 12 failing terms outside the unit, as expected after iteration 1.

**Hold-out.** Not run. SPER, CIT and GSH have no rings, so they are unaffected. FMN has a rigid core, so the rule
will apply to it.

## RC11. No multimodal angle or distance before iteration 3, without exceptions (2026-12-17, M35)

**What changed** (`SKILL.md` steps 3 and 4; `martini_rules.md` "Multimodal distributions" and the close-pair rule;
rule-classification S15; `shaker/agent/tags.py`; the Phase 0 D2 set and prompts).

| angle | before | after |
|---|---|---|
| multimodal, spans a distorted close pair | S15: iteration 2; R32: not before iteration 3 | iteration 3 or later |
| unimodal, spans a distorted close pair | iteration 2, stiff or not | same |
| any other multimodal angle | iteration 3 or later | same |

**Why.** The two rules contradicted each other. One harmonic term can't reproduce two peaks, so the model first
gets the terms that can be fitted well, and the next CG run shows whether the peaks appear without a term.

**Test set.** Iteration-2 sets from the existing bonds-only runs. "Before" is S15 without R32.

| molecule | before | after | waits for iteration 3 |
|---|---|---|---|
| 1MNA | 3 angles | AMD1-CO1-ARO1 | CO1-ARO1-ARO2, CO1-ARO1-ARO3 |
| GPC | 1 angle | same | none |
| TPP | 6 angles | PYR1-PYR3-PYR2, THA1-THA2-C1, THA2-C1-P1 | PYR2-PYR3-THA1, PYR3-THA1-THA2, C1-P1-P2 |

The close pairs those angles span (two in 1MNA, three in TPP) stay without a term for one more iteration, so
they remain comparison targets. No CG run was made with the new sets. The frozen Phase 0 fixtures keep the old
peak detector's hints, which call these angles unimodal, so their D2 answers don't change. The language models
haven't been re-run with the new prompt wording.

**Hold-out.** Not run.

## RC12. Never split the molecule (2026-12-17, M36)

**What changed** (`martini_rules.md` "Bonds and constraints"; rule-classification R41; `shaker/agent/policy.py`).

| | before | after |
|---|---|---|
| a step that leaves beads without any bond, constraint or virtual site to the rest | accepted | rejected |

**Why** (the molecule itself). Beads that nothing connects drift apart, and no angle or dihedral can be defined
over the gap. Every covalent molecule is one piece, so the rule holds for any of them.

**Test set.** The topologies of all our runs are connected (1MNA, GPC, TPP, BasicParam, NAPH, 2T, LTRP), so nothing
changes for them. In 2T the connection between the two rings is the bond between their dummies.

**Hold-out.** Not run. A valid topology is never affected.

## RC13. Divide and conquer: the exception to the stages, and what waits (2026-12-17)

**What changed** (`martini_rules.md` "Topology basics" and the divide-and-conquer section; `SKILL.md` iteration 1;
rule-classification R32; the wording of M35 and RC11). The code already worked this way.

| | before | after |
|---|---|---|
| the staging rule | iteration 1 has bonds and constraints only; the exceptions were only in the sections of the two constructions | names both exceptions: rigid units and divide-and-conquer links |
| borderline link torsion (widest peak sd 40–60°) | "if the AA torsion has clear minima" | waits for iteration 4, with a reason (R24) |
| link angle with several peaks | not said | waits for iteration 3 (R32); the torsion and its two angles go in together (R22), so if one waits, all three do |
| link torsion with several sharp peaks | iteration 1, but M35 said "no multimodal term" | iteration 1; M35 and R32 say "angle or distance" |

**Why.** Consistency: the link follows the rules of any other molecule, except that its terms don't wait for a CG
run to show they are needed. Spreading them over iterations 1–3 was considered and not done (user decision): it
costs two runs, the values come from AA either way, and a loose link could distort what is attached to the
fragments when the angles of iteration 2 are chosen.

**Test set / hold-out.** Only 2T has dummies. Its torsion has one sharp peak and its angles are unimodal, so nothing
changes for it. Not run.

## RC14. Stopping when no change is left to make (2026-12-19, M38, M39)

**What changed** (`SKILL.md` step 6; rule-classification S10; roadmap 6b, C5 and the outcome labels).

| | before | after |
|---|---|---|
| C1–C4 hold, C5 not yet, and no change is left to make | run the same itp again to measure the plateau | the plateau counts as reached; the final reruns follow (M38) |
| a criterion fails and the rules allow no change that could fix it | run on to iteration 10, then `not_acceptable` | `not_acceptable` at once, with what fails, what was tried and why each alternative was rejected (M39) |

**Why** (the run itself). Running the same itp again can only repeat the result within noise. It costs a run each
time, and noise could lift a failing term over its limit, which is what the margins of M33 guard against. The
labels don't change: the plateau never overrides a failing criterion (S12), so iteration 10 would give the same one.
For a failing term, "no change left" is checked in code, not taken from the decider: no allowed action on the term
or its alternatives, and each alternative measured and rejected (S11).

**Test set.** No verdict on an existing run changes; only how many runs it takes to reach it. The Phase 3 exit runs
will show it.

**Hold-out.** Not run.

## RC15. Angles inside a triangle of three constraints don't count for stopping (2026-12-19, M40)

**What changed** (`SKILL.md` step 6; `martini_rules.md` "Validation targets"; the notebook; rule-classification R18;
roadmap 6b, C3 and the outcome labels).

| | before | after |
|---|---|---|
| unimodal angle whose three beads are joined by three constraints | must be ✓/⚠ and not `mean-off` | doesn't count; listed in the report if it fails |
| the triangle's pairs | must be ✓/⚠ and not `mean-off` | same |
| an angle in a triangle with a bond | must be ✓/⚠ and not `mean-off` | same |

**Why** (the same reasoning as RC10). The constraints fix the triangle's angles, and no allowed change can correct
one that fails: R18 forbids an angle there, a constraint has no k, and shifting a constraint whose pair isn't off is
refused. The old criterion would have kept such a model from ever being accepted. A triangle with a bond still
counts, as the bond's k can be refined.

**Test set.** Existing runs, C3 before and after (`shaker_agent_work/phase3/m40_check.py`):

| run | no longer counted (OC, flags) | failing terms before → after |
|---|---|---|
| 1MNA iteration 1 (Phase 0 fixture) | ARO1-ARO2-ARO3 (0.20, `mean-off`), ARO1-ARO3-ARO2 (0.62, `mean-off`), ARO2-ARO1-ARO3 (0.53, `mean-off`) | 14 → 11 |
| 1MNA later (agent-built) | the same three (0.20, 0.62, 0.52, all `mean-off`) | 6 → 3 |
| 2T iteration 1, all three variants | S1-R3-R2 (0.61–0.63), S5-R6-R7 (0.59–0.60, `mean-off`) | 23 → 21, 7 → 5, 12 → 10 |
| GPC, TPP (iteration 1 and later), NAPH, LTRP | none | unchanged |

The NAPH and LTRP triangles are inside their built units, which RC10 already covers. 1MNA's later run still fails
three fixable terms (A02, A03, D01); before this change it could never pass C3.

**Hold-out.** Not run.

## RC16. SASA within 10 % is justified when no allowed change is left (2026-12-19, M41)

**What changed** (`SKILL.md` step 6; rule-classification S10; roadmap 6b, C2).

| | before | after |
|---|---|---|
| SASA within 10 %, C1, C3 and C4 have held, no allowed change left, fewer than two changes since they held | C2 fails; the run ends `not_acceptable` (M39) | C2 `pass_justified`, a caveat |
| the same, but the last change still brought SASA more than 0.5 points closer | C2 fails ("go on"), with nothing to go on with | C2 `pass_justified`, a caveat |
| changes still left to make | the M33 test: two changes, neither of the last two helped | same |
| SASA beyond 10 % | never passes | same |

**Why** (the rule's own wording). M1 accepts within 10 % "only when no further bonded change improves SASA while
following the other rules". With no allowed change left, none can, so the two-change test of M33 asked for changes
the rules don't allow. "No change left" is the code check of M39, and the RulesDecider acts on stiff ⚠ terms as well
as failing ones (rule S08), so every refinement the rules allow is tried first.

**Test set.** No existing run sequence reaches "no change left", so no verdict changes yet. On the later runs:

| molecule | SASA % of AA | stiff ⚠ terms with an allowed action | effect |
|---|---|---|---|
| 1MNA | 94.5 | none (A01 is at the angle cap) | once A02, A03 and D01 pass, C2 is justified instead of the run ending `not_acceptable` |
| GPC | 93.6 | one (`scale_k` on A03) | one change short of the M33 test; justified once nothing is left |
| TPP | 103.4 | two | within 5 %, unaffected |

**Hold-out.** Not run.

## RC17. S11's alternatives are tried, and code writes why each was rejected (2026-12-19, M43)

**What changed** (`SKILL.md` step 6; rule-classification S11; roadmap M39).

| | before | after |
|---|---|---|
| a failing term with nothing allowed left | its alternatives measured; the decider records why each was rejected | each alternative (up to 3, skip-bead first) gets the first allowed action in the fix order (R38), as the failing term would |
| an alternative with no allowed action in that order | rejected with the decider's reason | rejected; code writes the reason: the policy's finding against its action, or that the run reproduces it |
| "no allowed change left" (M39) | anything the policy accepts on the term or its alternatives | the fix order on the failing terms, their alternatives and the stiff ⚠ terms (S08) |

**Why** (the rule's own wording). S11 asks for alternatives to be measured and rejected for a reason before a term is
called unfixable; a coordinate that could hold the same degree of freedom has to be tried, not only measured. The
reasons follow from the policy and the runs, so code can write them. The fix order is what a decider is asked to
follow, so "nothing left" uses the same order: a `scale_k` on a term the run reproduces, or on a term whose mean is
off, is accepted by the policy but isn't a fix.

**Test set.** No verdict on an existing run changes. On 1MNA's later run, once A02, A03 and D01 have nothing left,
the RulesDecider adds propers on D02 (for D01) and D04 (the ring's out-of-plane dihedral, for A03); before, the run
would have ended `failed`. TPP's failing angle A05 has A03 and D01 as alternatives, and its failing pairs P09, P15,
P20, P24 and P27 the angles across them; its other failing pairs have none.

**Hold-out.** Not run.

## RC18. A borderline torsion at iteration 3 when nothing else is left (2026-12-19, M44)

**What changed** (`SKILL.md` step 3; `martini_rules.md`, divide and conquer; rule-classification R24).

| | before | after |
|---|---|---|
| a proper on a borderline torsion at iteration 3, other changes left | refused (from iteration 4) | same |
| the same, no other change left | refused, and the run ends `not_acceptable` at once (M39) | allowed, with a reason |

**Why** (the run itself). The wait gives the angles and refinements one run to act first (R24). With nothing else to
change there is nothing to wait for, and ending the run would give a label one iteration before the change becomes
allowed.

**Test set.** 1MNA's D01 and TPP's D04 are borderline. No existing run sequence reaches iteration 3 with nothing else
left, so no verdict changes yet; the Phase 3 exit runs will show it.

**Hold-out.** Not run.

## RC19. A term may change direction once (2026-12-19, M42)

**What changed** (`SKILL.md` step 5; rule-classification S16; `policy.py`, finding S16 (P6 until now)).

| | before | after |
|---|---|---|
| a `shift_ref` or `scale_k` that moves a term back a second time (up, down, up) | allowed; oscillation would end the run `needs_review` (6b) | refused |
| adding back a term that an earlier step removed | allowed | refused; replacing a term within one step stays allowed |
| a failing term with no move left | – | counts as nothing left to change (M39) |

**Why** (the run itself). Near the target σ_CG/σ_AA is about 1 and its sign is set by the run's noise (TPP's A03: k
58.7 → 59.3), so a term can be moved up and down for ever without a better model. The rule was decided and coded with
M42; this entry puts it in the skill, where the rule classification takes its rules from.

**Test set.** No existing run sequence moves a term back twice, so no verdict changes.

**Hold-out.** Not run.

## RC20. The next stage early when nothing is left (2026-12-19, M45)

**What changed** (`SKILL.md` step 3; rule-classification R05; `policy.py`, `Policy(stage=…)`). RC18 (M44) is one
case of it.

| | before | after |
|---|---|---|
| iteration 2, the iteration-2 set empty | nothing can be added, and the run ends `not_acceptable` at once (M39) | iteration 3's rules: any angle, dihedrals, skip-bead and multimodal terms, exclusions |
| iteration 2, nothing at iteration 3's stage either | – | iteration 4's rules (borderline torsions) |
| iteration 3, nothing else left | the borderline torsions (RC18) | same |
| a repair after an unstable run at iteration 2 | refused by the binding iteration-2 set (S07) | iteration 3's rules, so the repair goes in alone (G) |

**Why** (the run itself). The stages give the simpler terms one run to act first (R05). When a stage has nothing to
add there is nothing to wait for, and ending the run would give a label one iteration before the next changes become
allowed; running the same itp again would only repeat the result (M38). S10 still counts iterations, not stages.

**Test set.** The three Phase 0 fixtures (1MNA, GPC, TPP) have non-empty iteration-2 sets, so no verdict changes on
them. A molecule whose iteration-2 set is empty (one whose iteration 1 already reproduces every stiff angle, or whose
angles are all inside a rigid unit) will show it in the Phase 3 exit runs.

**Hold-out.** Not run.

## RC21. A refinement that had no effect isn't repeated (2026-12-19, M46)

**What changed** (`SKILL.md` step 5; rule-classification S16; `policy.py`, finding S16).

| | before | after |
|---|---|---|
| a `shift_ref` or `scale_k` on a term whose last two refinements each moved its OC by less than 0.02 | allowed, while it didn't change direction twice (RC19) | refused |
| a refinement whose run has no OC for the term | – | doesn't count as without effect |
| a failing term with no move left | counts as nothing left to change (M39) | same |

**Why** (the run itself). When something else holds a term (on 1MNA, the 1-3 bond CO1-ARO2, the constraints and
the improper fix CO1's position on the ring), refining it changes its parameters but not its distribution. S16 only
stopped a change of direction, so the same step could be repeated until the iteration limit, and a change always
looked available. Counted from the term's last values from AA, like the changes of direction; compared to 3
decimals, as the reason gives them.

**Test set.** The Phase 0 scorer's verdicts don't change (19 of 19 accepted). The 1MNA smoke run of Phase 3 step 5,
replayed: A11–A13 (refined at iterations 7–10 with their OC at about 0.45) are refused after run 9, so the run ends
there with nothing left instead of at iteration 10; the label stays `not_acceptable`.

**Hold-out.** Not run.

## RC22. An alternative counts in C3 once it has a term (2026-12-19, M47)

**What changed** (`SKILL.md` step 6; rule-classification S11; `criteria.py`, `orchestrator.py`, `tags.py`).

| | before | after |
|---|---|---|
| an alternative measured for S11, no term on it, ✗ or `mean-off` in the run | a failing term in C3 (M37) | a caveat: the label is at best `accepted_with_caveats` |
| the same alternative once the topology has a term on it | a failing term | same |
| D3 acting on the alternative (S11 stand-in, S08) | allowed | same |
| the out-of-plane dihedrals measured at iteration 1 for a construction (X09) | count in C3 | same |

**Why** (the run itself). An alternative is measured only when a term gets stuck, so whether it is judged depended
on the path: the same model could pass C3 in one run and fail it in another, and a new failing term could get stuck
in turn and bring its own alternatives. Once the topology has a term on it, it is judged like every other term.

**Test set.** The Phase 0 scorer doesn't measure alternatives, so its verdicts don't change (19 of 19 accepted). On
the 1MNA smoke run of Phase 3 step 5, D05 (AMD1-ARO1-ARO3-ARO2, OC 0.34) goes from a failing term to a caveat; the
label stays `not_acceptable`, as three other terms fail.

**Hold-out.** Not run.

## RC23. An unstable run that nothing repairs is undone (2026-12-20, M48)

**What changed** (`SKILL.md` steps 5 and 6; rule-classification S16; `orchestrator.py`,
`policy.py` finding S16, `deciders.py`, `criteria.py`).

| | before | after |
|---|---|---|
| an unstable run that type 10 can't repair (no type-1 angle a dihedral runs through) | the run ends `not_acceptable` (M39) | the run goes back to the last stable run, and D3 plans from that run's topology and comparison |
| an unstable run whose itp was itself a type-10 repair | another repair if one applies, else the end | the run goes back |
| the unstable itp differed from the one gone back to by one change (a term added or removed, a reference or k moved, a term made type 10) | – | that change isn't made again, whatever the step size |
| … by several changes | – | some can come back, one at a time; a step that would give the model all of them again is refused |
| a reference or k after an undone move | – | can't go past the value of the itp gone back to in the same direction again; the other way is allowed |
| the first run unstable, or the 10th | the end | the end; the message names the last stable itp, if any |
| `summary.json` | `itp` is the last run's, even if it crashed | also `last_stable_itp`; a run that ends on an unstable itp names it as the model to use |
| the history the rules read (R19, R02, S16) and C2's and C5's comparisons | every run | the runs that weren't gone back past |
| `state.json` | – | `undone` in each run gone back past: the iteration the run went back to |

**Why** (the run itself). On 1MNA with the ARO2 and ARO3 types swapped, iteration 9 lowered k on two S08 ring
angles and its run crashed at 76.6 ns. Type 10 repairs only an angle that a dihedral runs through, so nothing was
left, and the run ended with the crashed itp as its result; iteration 8's stable itp was named nowhere. Any step can
make a run unstable, an addition as well as a refinement (1MNA test E). Going back needs no run of its own, since
the stable itp has run already, but the unstable run still counts towards the 10 iterations. A smaller step in the
same direction stays refused: the size of a step is set by the run (R35, R36), not by the decider. A crash doesn't
say which change caused it (LINCS warnings and crash files show where the molecule blew up, not why, and `runSim`
keeps only their number), so only the unstable itp itself is refused, and the changes of a step come back one at a
time until the runs show the culprit. Running the crashed itp again with another seed wasn't adopted: an itp that
crashes about once in 200 ns would often pass the second time.

**Test set.** The Phase 0 scorer's verdicts don't change (19 of 19 accepted); none of its scenarios follows an
unstable run. The swapped 1MNA run, judged again from run 9 by the orchestrator on a copy: it goes back to
iteration 8, refuses `scale_k` on A11 and A12 together, and plans iteration 10 with `scale_k` A11 alone, the last
iteration (not simulated). If it is stable the label stays `not_acceptable`, with C3 failing on AMD1-ARO2,
AMD1-ARO3 and ARO2-CO1-ARO3 as in the exit's 1MNA; if it crashes, iteration 8's itp is `last_stable_itp`. With
each change refused (the first version), the run ended at iteration 9 with iteration 8's itp. None of the six exit
molecules had an unstable run, so their results don't change.

**Hold-out.** Not run.

## RC24. Dihedrals in C3: a multimodal one counts, one with a near-linear angle doesn't (2026-12-20, M49)

**What changed** (`SKILL.md` steps 3 and 6; `martini_rules.md` "Multimodal distributions"; rule-classification
R33, S08 and S05; `criteria.py`, `deciders.py`, `tags.py`; Shaker's `compare_bonded`).

| | before | after |
|---|---|---|
| a multimodal dihedral in C3 | exempt (a caveat if ✗) | counts: ✓/⚠ at OC ≥ 0.65, by OC only |
| `compare_bonded`'s `mean_off` on a multimodal dihedral | from its circular mean | always False, as for a flat one (RC9) |
| a multimodal angle or distance in C3 | exempt (R33) | same |
| a dihedral with one of its own angles `near-linear` in AA (S05: mean > 150° or p99 > 170°), whatever its shape | counts, unless another exemption applies | exempt, a caveat if ✗; not an S08 target |
| the reason a caveat gives, when several exemptions apply | – | the others first; "its angle … is near-linear" only when none of them does |

**Why** (the run itself, and NAPH). The exemption came from the skill: one harmonic term can't fit several peaks.
M35 settled that a proper dihedral can, but C3 kept exempting every multimodal candidate. 1MNA's torsion
AMD1-CO1-ARO1-ARO2 ended the exit at OC 0.35 and `mean-off`, never acted on; its proper (test C) was stable twice and
brought it to 0.93. The circular mean of two equal peaks is noise (NAPH: R between 0.003 and 0.065, two of four
dihedrals flagged `mean-off` at OC 0.87–0.90), so such a dihedral is judged by its OC. Through a near-straight
angle a dihedral's value comes from small deviations from a straight line (NAPH's R1-R3-R5 averages 176°). No
proper can go across that angle (R25), and the same motion has another quadruplet (1MNA's D04 and D03).

**Test set.** The Phase 0 scorer's verdicts don't change (19 of 19 accepted; its fixtures keep their old hints).
The RulesDecider's TPP D3 answer keeps its nine actions in another order: D02 and D03 now fail C3 and sort by OC
among the failing pairs. The six exit runs judged again with the new code (`shaker_agent_work/phase3/step8`,
`rejudge.py`): GPC, NAPH, LTRP and 2T take the same path to the same label (LTRP's caveats unchanged); 1MNA
diverges after run 4 (`add_proper D01` joins `add_improper D03`), TPP after run 3 (`add_proper D04` joins the
step). Both were rerun in `dev`, and both ended `not_acceptable` at the 10-iteration limit:
- 1MNA: the proper and improper fixed both dihedrals and the AMD1-ARO2 and AMD1-ARO3 distances, which the exit
  never fixed. Only the skip-bead angle ARO2-CO1-ARO3 failed from run 6 on (1.1° `mean-off`, OC 0.46); the exit
  ended with three failing terms.
- TPP: the same 11 non-dihedral terms as the exit's still fail. Two multimodal dihedrals now count and fail. The
  last run crashed at 32 ns, so the run names iteration 9's itp. That step only lowered the k of THA2-C1-P1 (0.7 →
  0.4; 13.0 at iteration 5), an angle the 1-3 bond THA2-P1 had set since iteration 3. Its type 10 guards the proper
  THA1-THA2-C1-P1 at 180° (R25). In the first crash frame only C1, the bead the two share, has gone. Iteration 10
  run again with the angle removed (D06 kept) crashed at 149 ns. With the proper removed too it was stable, and
  C3 failed on 16 terms instead of 13 (`phase3-plan.md`, step 8).

**Hold-out.** Not run.

## RC25. The itp to use (2026-12-20, M51)

**What changed** (`SKILL.md` step 6; `criteria.py` `itp_to_use`, `orchestrator.py`).

| | before | after |
|---|---|---|
| the model to use when a run ends without being accepted | the last run's itp, or the last stable one if the last run was unstable (M48) | the last stable itp, unless an earlier stable itp is clearly better |
| clearly better | – | SASA band no worse, C4 not lost, and more of the last stable run's failing terms at OC ≥ 0.67 than terms failing only in it, or the same failing terms with a better SASA band or a mean overlap at least 0.01 higher |
| `summary.json` | `itp`, `last_passing_itp`, `last_stable_itp` | `itp`, `last_passing_itp`, `itp_to_use` |
| the message | names the last stable itp when the last run was unstable | also names an earlier itp that is clearly better, with its failing terms, mean overlap and SASA against the last stable one's |

**Why.** Nothing compared the itp named with the earlier ones, so a late step that made the model worse, by the
rules or by a model going on after them (M50), left the user pointed at the worse itp. The margins are the ones the
labels use (M33, C5), so the choice is no noisier than the label.

**Test set.** The labels can't change: any run that passed C1–C5 went to its reruns. On the existing runs (the six
exit runs and step 8's 1MNA and TPP) `itp_to_use` names the same itp as their summaries (checked on copies,
`shaker_agent_work/phase4/u_check/`).

**Hold-out.** Not run.

## RC26. Candidate: no 1-3 bond in place of an angle that comes near 180° (2026-12-23, user)

**A candidate for Phase 4's hold-out check (M59, `phase4-plan.md` V), not applied in `shaker/` or the skill.** It runs
from `evals/phase4/variants.py` as `no_stand_in_near_180`.

**What it would change** (R22; `policy.py`).

| | now | with the candidate |
|---|---|---|
| a dihedral without one of its angles | allowed if a 1-3 bond or a constraint joins the angle's outer beads | the same, unless that angle came near 180° in the last run (its CG mean + 3 sd reaches 160°): then the angle itself has to be a term |
| a dihedral that was already so before the step | – | not held against later steps |

**Why.** A dihedral isn't defined when three of its beads are in line, and its forces grow without limit near there.
A 1-3 bond is a weak guard against it: close to 180° the 1-3 distance hardly changes with the angle. A type-10 angle
term does prevent it (R16), but only if the angle is a term. The last run shows whether the angle goes there; the AA
doesn't, as the CG angle without a term can be much wider than its reference.

**Test set.** In the saved runs (four rounds of Phase 4, and the baseline) a 1-3 bond stood in for an angle that
reaches 140° in AA 11 times. The 5 with mean + 3 sd at 167° or more crashed (TPP, D03 through A03); the 6 at 154° or
less were stable (1MNA, 2T).
- A first form, no stand-in for any angle that reaches 140° in AA, was dropped: it would refuse 1MNA's stable steps,
  the baseline's among them.
- Of the 310 saved D3 answers, the candidate refuses the five steps that crashed and no other. No step of the
  baseline changes.
- **The run on all six molecules (guard 2) is left out (user):** on the other five, the 184 saved D3 questions are the
  same with and without the candidate.

| TPP, dev profile | crashes | failing terms | mean OC | label |
|---|---|---|---|---|
| qwen4: four rounds without → with | 2, 1, 2, 2 → 0 | 15, 13, 13, 12 → 13 | 0.726, 0.726, 0.734, 0.715 → 0.731 | not_acceptable → the same |
| Opus: four rounds without → with | 0, 0, 0, 1 → 0 | 15, 15, 13, 9 → 11 | 0.748, 0.716, 0.733, 0.754 → 0.722 | not_acceptable → the same |

It prevents the crash; the model of TPP isn't better for it (`evals/phase4/results/2026-12-23_no_stand_in_near_180.md`).
The 160° comes from these 11 cases.

**Weaker than it looked (2026-12-23, `evals/phase4/results/2026-12-24_comparison1_tpp.md`).** Of eight more TPP runs with
the candidate, one crashed: a 1-3 bond stood in for A05 at mean + 3 sd 155°, under the limit, and the angle drifted to
166° before the crash. The cause isn't confirmed: the crash frames don't show A05 near 180°, and later iterations were
stable with it at 168–173°. Four more TPP runs (2026-12-24) had no crash. The hold-out check has to weigh this.

**Hold-out.** Not run yet: it is one of the candidates of the check at the end of Phase 4. If it is kept, R22 in
`rule-classification.md` changes too, which needs approval.

## RC27. Candidate: the 1-3 bond across a failing angle whose k is at the cap (2026-12-24, user)

**On hold until more molecules have tested it (user, 2026-12-24; `phase4-plan.md` step 8), not applied in `shaker/` or
the skill.** It runs from `evals/phase4/variants.py` as `bond_across_capped_angle`.

**What it would change** (R38; `RulesDecider._first`).

| | now | with the candidate |
|---|---|---|
| a failing angle whose k is at the cap (R17), not mean-off | nothing: `scale_k` can't raise k | `add_1_3_bond` on the pair across it, if the policy allows it (R19) |

**Why.** The cap keeps an angle term softer than its reference asks for, so its distribution stays too wide. R19 allows
a 1-3 bond then, and the two hold the angle together. But the fix order goes by failing term, and the pair itself
passes, so the rules never get to it. The models did, under M50.

**Test set.** S1-U4-U8 and U4-U8-S5 of 2T failed in 24 of 24 stable runs without the bonds and passed in 10 of 10 with
them. On the saved runs the candidate changes steps only on 2T.

| 2T, RulesDecider, dev profile | iterations | failing terms | mean OC | label |
|---|---|---|---|---|
| without → with (and RC28, which didn't act) | 2 → 2 | 2 → 0 | 0.825 → 0.897 | not_acceptable → accepted_with_caveats |

**Open.** It added a third bond that 2T doesn't need, as it acts in the same step as other new terms that may fix the
angle. A narrower form would wait for those (`evals/phase4/results/2026-12-24_two_rule_candidates.md`).

**Hold-out.** Not run yet. If it is kept, R38 in `rule-classification.md` and the skill change too, which needs approval.

## RC28. Candidate: C3 passes an angle that its distances hold (2026-12-24, user)

**On hold until more molecules have tested it (user, 2026-12-24; `phase4-plan.md` step 8), not applied in `shaker/` or
the skill.** It runs from `evals/phase4/variants.py` as `angle_held_by_distances`.

**What it would change** (C3; the orchestrator's outcome only, the decider still sees the angle as failing).

| | now | with the candidate |
|---|---|---|
| a failing angle whose three distances pass in the run, with no allowed change left but removing a term, for it, the pair across it or its measured alternatives | C3 fails | C3 passes, with a caveat that names the angle and its OC |

**Why.** Three distances fix an angle. If the run reproduces all three and the angle is still off, moving it would put
a distance off. Means don't have to agree: the angle of a triangle with the reference's mean distances isn't the
reference's mean angle, and for a narrow angle with a small sd that difference is enough to fail. C2 has the same form
for SASA (M41).

**Test set.** 1MNA's ARO2-CO1-ARO3 failed in all 104 stable runs, 1.1° off at best (AA 29.4 ± 0.8°); a triangle of AA's
mean distances has 30.6°. On the saved runs the candidate covers this angle and AMD1-CO1-ARO1 on 1MNA, two angles in one
2T run, and none on the other four molecules.

| 1MNA, RulesDecider, dev profile | iterations | failing terms | mean OC | label |
|---|---|---|---|---|
| without → with (and RC27, which didn't act) | 10 → 7 | 1 → 2, both with a caveat | 0.844 → 0.843 | not_acceptable → accepted_with_caveats |

It changes the verdict, not the model. A model isn't asked M50's last question when nothing else fails.

**Hold-out.** Not run yet. If it is kept, C3 in `rule-classification.md` and the skill change too, which needs approval.
