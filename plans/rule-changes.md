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
free, SC1-SC5 constrained). Decision needed: keep the paper's diagonal hinge for every unit, or rank
first by the sharpness of the constrained pairs (the old order) and use the diagonal only to break
ties. The ties would need a tolerance (frame-pair sds within ~0.01 Å counted as equal): in NAPH the
largest sds differ by 0.002 Å, and without it the old side-sharing pick returns.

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
