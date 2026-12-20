# Rule classification for the Shaker agent (draft for review)

Reviewed 2026-12-04: review questions answered (see end); rows reviewed by the maintainer (only change: R06 I → J). The policy engine is built from this version. Source rules: `agentic_automation/martini_rules.md` and `agentic_automation/SKILL.md`.
The **src** column says where each rule comes from: `rules` = `martini_rules.md`,
`skill N` = `SKILL.md` workflow step N, `skill` = `SKILL.md` outside the steps.
Row IDs: R = from `martini_rules.md` sections, S = SKILL.md-specific, X = rigid units and virtual-site constructions. Roadmap context: `shaker-agent-roadmap.md`
sections 5.2, 6 and 6b. Decisions M1–M36 apply (skill wins over reference
topologies; rigid units are built with virtual sites from iteration 1, M21, which supersedes M2).

## How to review

Each rule gets one or more classes:

| class | meaning | where it lives |
|---|---|---|
| **I** invariant | a hard check; the policy engine rejects any topology or action that breaks it, whatever the model says | policy code |
| **C** calculation | a number code computes; the model never types it | estimator / calculators |
| **T** tag | code labels candidates (e.g. `obvious`, `near_linear`, `flat`); the model chooses among tagged candidates | survey / comparison code |
| **J** judgement | stays in the decision prompt; the model decides and writes a reason | per-decision prompt |
| **G** gate / stop criterion | already specified in roadmap 6b (G1–G3, C1–C5) | policy code |
| **X** out of scope v1 | virtual sites / rigid units (M2); no row uses it since M21 (2026-12-08) | — |
| **N** notebook only | applies to the Claude Code + Jupyter skill, not agent mode | SKILL.md only |

Thresholds in the "how in code" column come from the rule text or from the
review answers at the end.

## Topology basics

| id | rule (short) | src | class | how in code | notes |
|---|---|---|---|---|---|
| R01 | `nrexcl = 1` | rules | I | renderer always writes 1; no action can change it | |
| R02 | Explicit `[ exclusions ]` are a last resort: none in iterations 1–2, later only when a bond/constraint/angle can't fix the pair; justify each | rules, skill 5 | I + J | I: no exclusion before iteration 3; an exclusion for pair i-k needs journal evidence that an angle spanning it **and** a 1-3 bond/constraint were tried and the pair stayed ✗ or `mean-off`. J: the reason text | No count cap; evidence per exclusion only (Q13) |
| R03 | Exclusions within a rigid unit, and between the fragments of a divide-and-conquer link, go in from iteration 1 | rules | C + I | C: the generator writes the unit's exclusions; code writes those between fragments (every bead of one with every bead of the other). I: the iteration-1 stage gate admits both with their construction (X02, X03, X08); R02 doesn't apply to them | M21, M22 |
| R04 | Bead order and itp indices follow the mapping dict | rules | C | topology model indexes from the mapping; renderer writes it | |
| R05 | Terms in stages: iteration 1 bonds/constraints only; iteration 2 obvious angles; iteration 3+ other angles and dihedrals, only where the CG run shows need | rules, skill 3 | I | stage gate on the action set per iteration: iteration 1 = bonds/constraints; 2 = angles tagged `obvious`; 3+ = all kinds; when nothing is left at an iteration's stage, the next stage's changes are allowed at once (M45) | Exceptions, built in full in iteration 1: rigid units (X02, X03) and divide-and-conquer links (X08) |
| R06 | One logical change (group) per iteration where possible | rules, skill 3, skill 5 | J | the D3 prompt asks for one *logical group* per iteration (terms acting on the same bead or on beads within one bond of each other, or one kind of fix applied together, e.g. type 10 on several angles of one chain) and for a reason when the model proposes more. Code doesn't reject; the journal records how many groups each iteration changed | Q5; changed I → J in review |

## Bonds and constraints

| id | rule (short) | src | class | how in code | notes |
|---|---|---|---|---|---|
| R07 | r0 and k by Boltzmann inversion from the mapped AA distribution (k = kT/σ²) | rules | C | `bonded_estimator` term records (S4) | r0 can be ~0.03 Å off for sharp distributions; the comparison catches it |
| R08 | Constraint when k > 25 000 kJ mol⁻¹ nm⁻² | rules, skill 3 | C | estimator converts; model can't override | M4/M5: disagreement with references is accepted. Exceptions: a unit's frame pairs are constraints whatever their k (X02, X03); a bond to a virtual site never is (X04) |
| R09 | Don't over-constrain; prefer harmonic bonds for non-ring connections unless extremely sharp | rules | C | covered by R08: "extremely sharp" means k > 25 000; no separate test | Q2; rule text reworded |
| R10 | Never a constraint network that fixes the same geometry twice | rules | I | rigidity count: in any subset of n ≥ 3 beads, constraints ≤ 3n − 6; rejects e.g. all triangles plus cross pairs | accepted |
| R11 | At most 4 constraints per bead | rules, skill 3 | I | count per bead | |
| R12 | Avoid very obtuse constraint triangles | rules | T | tag a constraint triangle with an interior angle > 150° (AA mean); no rejection | Q7 |
| R13 | Don't scale bond lengths to improve SASA | rules, skill 6 | I | no action changes r0 except `shift_ref`, and `shift_ref` only moves r0 by the measured CG−AA offset of that term | |
| R41 | Never split the molecule: all beads stay connected through bonds, constraints and virtual sites | rules | I | after every step, one connected piece (a site is connected to its frame); angles, dihedrals and exclusions don't count | Added 2026-12-17 (roadmap M36) |

## Angles

| id | rule (short) | src | class | how in code | notes |
|---|---|---|---|---|---|
| R14 | Type 1 harmonic for θ0 up to ~140° | rules | C | default function type | |
| R15 | Near-linear angle on its own: type 1 up to the cap is fine; prefer it over a 1-3 bond | rules | T + J | tag `near_linear`; J chooses angle vs bond, with the preference stated in the prompt | |
| R16 | Angle inside a (proper or improper) dihedral that can approach 180° gets type 10, or pick another quadruplet | rules, skill 3 | C + I | C: estimator sets type 10 when at least 1 % of the AA distribution is at ≥ 140° and the angle is in a listed dihedral (current code); for an angle already in the topology, code switches it in the step that adds the dihedral (roadmap M34). I: reject any dihedral whose angle is type 1 with at least 1 % of its AA population at ≥ 140° | Q1, Q4: 140°, at least 1 % of the population (changed from "any population" 2026-12-07, roadmap M18). Broader than the `near_linear` tag on purpose (M19) |
| R40 | A type-10 angle that no dihedral runs through anymore (its dihedral was removed) goes back to type 1, with the harmonic estimates | skill 3 | C | code switches it in the step that removes the last dihedral; reference and k from the estimator on the angle alone (no dihedral in its targets) | Added 2026-12-08, the reverse of R16. C + I + J until 2026-12-17: the model no longer requests it (`set_type1` removed, roadmap M34) |
| R17 | Cap k_θ at 250 kJ mol⁻¹ rad⁻² | rules | C + I | estimator caps; policy also caps after `scale_k` and rejects > 250 from any source | Holds even where AA data or a reference wants more (M5, Q3) |
| R18 | No angle inside a constraint triangle | rules | I + G | I: reject angle i-j-k if i-j, j-k, i-k are all constraints; bond or mixed triangles allowed. G: such an angle doesn't count in the unimodal-term criterion (C3); a failing one is a report caveat, so the label is at best `accepted_with_caveats` | Q8; G added 2026-12-19 (roadmap M40) |
| R19 | 1-3 bond/constraint for a close non-neighbour pair only if it closes a ring triangle, or no angle can hold it (angle added and pair still ✗/`mean-off` next run, or angle k capped) | rules, skill 5 | I | precondition from journal: ring triangle from S1 survey, or earlier angle on that pair with ✗/`mean-off` result or `capped_from` set | |
| R20 | Skip-bead angles and second angles on an already targeted region: iteration 3+ only | rules, skill 3 | I + J | I: stage. J: the model decides whether such an angle is needed and which one, with a reason | |
| R21 | When two angles fix the same geometry, take the one further from 180° if either is near-linear; otherwise the stiffer one (smaller sd) | skill 3 | T + J | code lists angles sharing a DOF (vertex and one outer bead shared, other outer beads bonded) with their means, sds and `near_linear` tags | Q6. Changed 2026-12-07 (roadmap M17): "further from 180°" alone could prefer a broad angle that a soft harmonic term can't reproduce. |

## Dihedrals

| id | rule (short) | src | class | how in code | notes |
|---|---|---|---|---|---|
| R22 | No dihedral (proper or improper) without both its angles, or a 1-3 bond/constraint replacing an angle (i-k for i-j-k, j-l for j-k-l). Nothing else counts | rules, skill 3 | I | check at action time and on the rendered topology | |
| R23 | Impropers (type 2) keep substituents in a ring plane / rings planar; estimator handles ±180° wrap | rules | C + J | C: values. J: the model decides whether an improper is needed (e.g. a substituent leaving the ring plane in the CG run), with a reason | |
| R24 | Proper dihedrals only with clear minima (one or more clear peaks, each with circular sd below ~40–60°); flat torsions get no term | rules, skill 3 | T + I | T: from the peaks of `describe_distribution`, not the sd of the whole torsion: `flat` if it has no clear peak or the widest one has sd > 60°, `sharp` if the widest is < 40°, `borderline` between. I: reject a proper on `flat`; `borderline` only from iteration 4 with a reason, or at iteration 3 when no other change is left (M44) | Q9 |
| R25 | Never a proper dihedral across an angle that can approach 180°: use type 10 or type 11, or another quadruplet | rules | I | same check as R16; v1 offers type 10 or another quadruplet, no type 11 | Q10 |
| R26 | Out-of-plane preference often comes from two angles alone; check before adding a dihedral | rules | J | prompt; code supplies the CG distribution of the unparameterized dihedral | |
| R27 | Rotation between rigid parts: try quadruplets from both ends; pick the sharpest whose two angles stay < 140°; don't reject a DOF because its obvious quadruplet crosses a near-linear angle | rules | T + J | T: code enumerates alternative quadruplets for the same central bond with circular sd and max AA angle | |

## Terms off the bonded frame

| id | rule (short) | src | class | how in code | notes |
|---|---|---|---|---|---|
| R28 | Skip-bead angles/dihedrals: iteration 3+ only | rules | I | stage gate | |
| R29 | Skip-bead angle when chain angles for the same geometry are broad, multimodal or near-linear and the skip-bead one is sharp and unimodal; use it instead of the chain angles | rules | T + J | T: code pairs each skip-bead candidate with the chain angles it could replace and their tags | |
| R30 | A skip-bead term and a chain term on the same DOF: pick one | rules | I | reject when a skip-bead angle and the chain angles whose beads it spans are both present (Q6) | |
| R31 | Skip-bead dihedrals rarely, mainly for the relative plane of rigid parts; its own angles < 140° | rules | I + J | I: its angles exist (R22) and have no AA population ≥ 140°. J: the model decides whether a skip-bead dihedral is needed at all (only when no chain quadruplet sets the relative plane of two rigid parts cleanly) and which one, with a reason | |

## Multimodal distributions

| id | rule (short) | src | class | how in code | notes |
|---|---|---|---|---|---|
| R32 | Multimodal angle/distance: (1) leave free if CG already shows the peaks, (2) unimodal alternative coordinate, (3) close peaks: one harmonic on mean/sd, (4) far peaks: weak mean/sd term, report low overlap. Never before iteration 3, the angles of a divide-and-conquer link (X08) included. Dihedrals aren't covered: several sharp peaks are clear minima (R24) | rules, skill 3 | T + I + J | T: `multimodal` (needs a calibrated detector, roadmap S3/4); code lists alternative coordinates. I: no multimodal angle or distance before iteration 3. J: which option | Detector reliability is an open technical risk (roadmap 4) |
| R33 | Multimodal angles and distances are exempt from C3, with or without a term: a mean/sd (harmonic) term can't reproduce their peaks. A multimodal dihedral counts, by OC only. A dihedral with a near-linear angle of its own (S05) is exempt, whatever its shape (a caveat if ✗) | skill 6 | C | stop-criteria evaluator (`criteria._exempt`); `compare_bonded` never flags a flat or multimodal dihedral `mean-off` | dihedral parts 2026-12-20 (roadmap M49) |
| R34 | No tabulated potentials | rules | I | renderer has no tabulated type | |

## Refinement

| id | rule (short) | src | class | how in code | notes |
|---|---|---|---|---|---|
| R35 | Mean offset: shift reference by the observed offset, opposite direction; keep k | rules, skill 5 | C | `shift_ref` action; code computes | |
| R36 | Width mismatch: k_new = k_old · (σ_CG/σ_AA)² | rules, skill 5 | C | `scale_k` action; code computes, then R17 cap and R08 conversion apply | |
| R37 | Everything too compact: look for close 1-3 pairs first; angle, then bond/constraint, exclusions last | rules, skill 5 | T + J | T: close pairs (< 5.5 Å, not bonded and not spanned by an angle) listed first in D3 digest | |
| R38 | Fix order: missing term > offset > width > type 10 | skill 5 | J | stated in D3 prompt; code computes the amounts | |
| R39 | Always check emergent observables, not only fitted terms | rules, skill 5 | C | comparison targets always include all candidate angles/dihedrals, end-to-end distances, close pairs | |

## Survey, choice and stopping (SKILL.md)

| id | rule (short) | src | class | how in code | notes |
|---|---|---|---|---|---|
| S01 | Mapping and bead types are the user's; don't change them | skill | I | no action can edit the mapping | |
| S02 | Mapped SASA vs AA: ✓ ≤ 5 %, ⚠ ≤ 10 %, ✗ beyond → stop and tell the user; continue only on explicit request | skill 2 | G | G1 with `force_mapping` override (M11) | |
| S03 | Candidate bonds are the surveyed neighbour pairs; pick the pairs that reflect the chemistry (usually each bead to the one it hangs from); beads joined through the same unmapped atoms need not all be bonded | skill 3 | T + J | T: `bead_neighbours` gives each pair's link kinds and linker atoms (roadmap S1, done). No default "hangs-from" set. J: D1 picks the pairs | |
| S04 | Non-neighbour pairs closer than ~5.5 Å feel full LJ; comparison targets from iteration 1 | skill 3, skill 4 | T + C | tag `close_pair` at < 5.5 Å for all bead sizes; always in comparison targets | Q11 |
| S05 | Survey tags: near-linear (mean > 150° or p99 > 170°), flat (dihedral with no clear peak), planar (near 0/180° with sd < 20°), unimodal | skill 3 | T | computed from AA distributions (`describe_distribution` flags); whether an angle in a dihedral needs type 10 is R16's 140° rule (stability); the 150°/170° tag decides whether a dihedral through the angle counts in C3 (R33, M49) | Q1 |
| S06 | Terms the CG run already reproduces need no term | skill 3 | T + warn | T: `reproduced` = CG OC ≥ 0.80 and not `mean-off`. Adding a term to a `reproduced` DOF gives a policy warning, not a rejection | accepted |
| S07 | Iteration 2 "obvious" angles: stiff (sd ≲ 15°), unimodal, along connected beads, missed by the CG run | skill 3 | T + J | T: `obvious` = sd ≤ 15°, unimodal, chain path, not `reproduced`. J: D2 picks among `obvious` | Threshold kept 2026-12-07 (roadmap M15): a broader unimodal angle waits for iteration 3 |
| S15 | Iteration 2 also: a close non-neighbour pair that the bonds-only run distorts gets the angle spanning it, if that angle is unimodal; a multimodal one waits for iteration 3 (R32) | skill 3 | T + J | T: `spans_distorted_close_pair` = the angle's outer beads are a `close_pair` (S04) that is ✗ or `mean-off` in the iteration-1 run; such an angle joins the iteration-2 set even if not stiff, but never if `multimodal` (R32) or inside a constraint triangle (R18). J: D2 includes it | Multimodal angles left out 2026-12-17 (roadmap M35). Confirmed by the maintainer 2026-12-07 (roadmap M16; added 2026-12-06, missed in the first pass, listed after S07 because it belongs to the same step). Conflicts with R21 on 1MNA: A03 spans the distorted pair P07, but R21 keeps A02 instead (Phase 0 accepts A03 either way; see `evals/phase0/README.md`) |
| S08 | Iteration 3+ candidates: terms ✗/⚠ or `mean-off` while "reasonably stiff" in AA | skill 3 | T + J | T: `stiff_enough` = angle sd ≤ 25°, dihedral whose widest peak has circular sd ≤ 40°; never a dihedral with a near-linear angle of its own (R33, M49) | Q12 |
| S09 | Near-linear angle fine in iteration 2 if no dihedral is planned through it | skill 3 | J (+ I later) | the R16 invariant catches it when a dihedral is added later | |
| S10 | Stop: C1 stability, C2 SASA ✓ or justified ⚠ (the last two changes didn't bring it closer, or no allowed change is left, M41), C3 unimodal ✓/⚠ and not `mean-off`, C4 mean OC ≥ 0.50, C5 plateau < 0.01 or no change left to make (M38); max 10 iterations. A criterion still failing with no allowed change left to make ends the run `not_acceptable` at once (M39) | skill 6 | G | roadmap 6b; iteration budget as I | |
| S11 | Before calling a unimodal ✗/`mean-off` term unfixable, measure up to 3 alternative coordinates (skip-bead first), try each in the fix order, and record why each was rejected. An alternative counts in the unimodal-term criterion only once it has a term | skill 6 | I + C + G | C: code enumerates and measures alternatives, and writes why each was rejected: the policy's finding against its first action in the fix order (R38), or that the run reproduces it. I: no term is unfixable while an alternative is unmeasured or has an allowed action (M39). G: an alternative without a term doesn't count in C3; a failing one is a report caveat, so the label is at best `accepted_with_caveats` | J → C for the reasons, and tried in the fix order: roadmap M43. G added 2026-12-19 (roadmap M47) |
| S12 | Plateau never overrides an open unimodal ✗/`mean-off` term | skill 6 | G | in the C5 evaluator | |
| S16 | A term's reference or k may change direction once; a term removed earlier isn't added again; a term whose last two refinements each moved its OC by less than 0.02 isn't refined again; after an unstable run that type 10 can't repair, the unstable itp isn't built again | skill 5 | I | reject the `shift_ref` or `scale_k` that would move a term back a second time, counted from its last values from AA (added, or estimated again when its type changed), and adding back a term an earlier step removed; replacing a term within one step stays allowed. Reject a `shift_ref` or `scale_k` on a term whose last two refinements, counted the same way, each moved its OC by less than 0.02 (to 3 decimals); a refinement whose run has no OC for the term doesn't count as without effect. Computed from the runs' stored topologies and comparisons. After an unstable run that no repair fixes (R16), or whose itp was itself a repair, the orchestrator goes back to the last stable run and plans from it. Reject a step that would give the model all the changes of an itp gone back past again, counted from the itp gone back to (a term added or removed, a reference or k moved the same way at any step size, a term made type 10): a single change isn't made again, several come back one at a time. Those runs still count towards S10 and are left out of the history the other checks read | roadmap M42 (risk P6); the no-effect part added 2026-12-19 (roadmap M46); the undo part added 2026-12-20 (roadmap M48). A failing term with no move left falls under M39 |
| S13 | Itp written once from the footer, then edited by hand | skill 3, skill 5 | N | agent re-renders the itp from the topology model every iteration (roadmap 4b) | |
| S14 | Operating rules 1–6 (Jupyter MCP, output size, SVG/PNG, long cells, cell order, scratch cells) | skill | N | | |

## Rigid units and virtual-site constructions (built in iteration 1, M21, M22)

| id | rule (short) | src | class | how in code | notes |
|---|---|---|---|---|---|
| X01 | Fused unit = 3-bead rings sharing an edge or vertex with every pair sd ≲ 0.1 Å (none > 0.15 Å) | rules | T → G2 | `rigid_units` tags each unit `rigid` (≤ 0.10 Å), `borderline` (≤ 0.15 Å) or `flexible` from raw pair-distance sds; G2 builds rigid and borderline units (6b) | borderline units count, with a report note: roadmap M27 |
| X02 | A fused unit is built as a hinge: 4 frame beads whose two triangles share a diagonal, the four sides and that diagonal constrained, an improper for the fold, every other unit bead a `virtual_sitesn` site; mass on the frame; exclusions in the unit | rules, skill 3 | T + J + C + I | T: `vsite_frames` lists the frames, buildable diagonal hinges first, with the reconstruction error over the AA, frame-pair sds, fold and attachment beads. J: the model takes the first one, or another with a reason. C: the generator writes sites, constraints, masses (on a mapping copy) and exclusions; the estimator the improper. I: reject a triangle while a hinge is buildable, and a side-sharing hinge while a diagonal one is | M23. No error limit, the error is reported: roadmap M27 |
| X03 | Only when no hinge is buildable: one constrained 3-bead triangle, every other unit bead a `virtual_sites3` site, said in the report; triangle choice criteria | rules | T + J + C | T: `vsite_frames` gives each criterion (inside count, shortest/longest side, side sds, worst-case error, attachment bead on the frame). J: the choice, with a reason. C: the generator writes sites, constraints, masses and exclusions; code adds the report note | Also for large rigid cores (X06) |
| X04 | No constraint involving a virtual site (GROMACS refuses it); a bond to a site stays a bond | rules | I + C | I: reject a constraint with a site; C: `bonded_estimator(virtual_sites=)` keeps the bond and caps k at the constraint threshold | cap kept: roadmap M29 |
| X05 | A unit's own geometry gets only its frame's terms (constraints, a hinge's improper): no other bonds, angles or dihedrals entirely within the unit. After iteration 1 the frame's constraints, the sites, their masses and the unit's exclusions don't change | rules | I | reject a term whose beads all lie in a built unit, unless it is a frame term; reject any action on a frame constraint, a site or the unit's exclusions (a hinge's improper can be refined) | `inside_terms` lists the survey candidates this removes; roadmap M32 |
| X06 | A large rigid core is everything except the flexible parts: attached beads join only if the enlarged group still counts, every pair included | rules | T + J | T: `rigid_units(..., beads=[...])` marks the enlarged group; J: which attached beads to add | |
| X07 | Dummies (type U) mean divide and conquer. Each must sit at the centre of one rigid fragment: its frame is exactly a 3-bead ring or a fused unit, and no bead is in two frames. Otherwise stop before any bonded work and tell the user | rules, skill 3 | T → G2 | T: `bead_neighbours` gives `dummies` (with their frames) and `dummy_links`. G2: `needs_review` if a dummy doesn't fit, or if its frame has more than 4 beads | M22; roadmap O11, O12. Without dummies: ordinary terms, and the report says the construction would need them |
| X08 | Fragments are joined only through their dummies, in iteration 1: the dummy–dummy bond, one linking angle per fragment, the torsion dihedral with its own two angles if the torsion has clear minima, and the exclusions (R03). No other term between the fragments in iteration 1 | rules, skill 3 | C + I | C: code builds the dummies (`virtual_sitesn`, mass 0) and picks the beads of each angle and of the torsion from the AA; the estimator gives the values. I: R16, R22 and R24 apply to the torsion as to any dihedral; reject any other term between the fragments in iteration 1 | M22, M24, M25 |
| X09 | After iteration 1, decide whether the link needs another term, by the general rules and stages | rules, skill 5 | C + J | C: the comparison includes the link's terms, each dummy's out-of-plane dihedrals (the survey doesn't list them) and a few pairs between the fragments. J: the model decides and reports the numbers | M24, M25 |
| X10 | Terms with every bead inside a built unit don't count in the unimodal-term criterion, except a hinge's improper; the failing ones go in the report | rules, skill 6 | G | C3 evaluator skips them; each failing one is a caveat, so the label is at best `accepted_with_caveats` | roadmap M32 |

## Review answers (2026-12-04)

| q | topic | answer |
|---|---|---|
| Q1 | near-linear thresholds | 140° (at least 1 % of the population, M18) whenever a dihedral runs through the angle; 150°/170° only for the standalone `near_linear` tag. Two definitions on purpose (roadmap M19, 2026-12-08): unifying them in either direction regressed TPP. 11 AA angles of the test molecules pass the 140° test without the tag |
| Q2 | constraints vs "prefer bonds" | k > 25 000 is the only test; the "prefer bonds" line is reworded |
| Q3 | "data wins" vs invariants | invariants are hard; AA data only overrides tag/judgement guidance, with a report note |
| Q4 | type-10 population | at least 1 % of the AA population at ≥ 140° (changed 2026-12-07, roadmap M18; was "any population") |
| Q5 | logical group | same bead or beads within one bond, or one kind of fix applied together. Guidance to the model (R06 is J), not a hard check |
| Q6 | same DOF | two angles share a DOF when they share the vertex and one outer bead and their other outer beads are bonded; a skip-bead angle shares a DOF with the chain angles whose beads it spans |
| Q7 | obtuse constraint triangle | > 150°, tag only |
| Q8 | angles in triangles | forbidden only in constraint triangles |
| Q9 | proper-dihedral sharpness | reject > 60°; allow < 40°; 40–60° only from iteration 4 with a reason (sd of the widest peak since M26, 2026-12-16; was the whole torsion's) |
| Q10 | type 11 | not in v1; type 10 only |
| Q11 | close-pair cutoff | one 5.5 Å cutoff for all bead sizes |
| Q12 | "reasonably stiff" | angle sd ≤ 25°, dihedral circular sd ≤ 40° (sd of the widest peak since M26, 2026-12-16; was the whole torsion's) |
| Q13 | exclusions per iteration | no cap; evidence per exclusion |
| — | `reproduced` tag | CG OC ≥ 0.80 and not `mean-off`; warning only |
| — | constraint rigidity count | ≤ 3n − 6 per subset of n ≥ 3 beads, hard check |
