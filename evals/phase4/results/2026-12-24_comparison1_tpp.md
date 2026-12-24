# Phase 4, comparison 1: a pair held too far apart (TPP), 2026-12-23 and 24

**With all the digest's candidates, 3 of 4 TPP runs are `accepted_with_caveats`, one of them qwen4's first pass.** The
fourth (qwen4) missed on one dihedral, OC 0.639 for a limit of 0.65.

TPP's pair PYR3–THA2 is exempt from C3 (multimodal). Without a term the run holds it at 5.1 Å (AA 3.3 Å), which pushes
the beads beyond it out of place. It needs the angle across it, then a 1-3 bond. Two candidates tell the models
(`evals/phase4/variants.py`, user), and a third, `swap`, deals with what still failed after them (below):

- **`exempt_pair`**: a paragraph in D3's instructions.
- **`held_apart`**: the same from code, in the digest. It marks such a pair HELD APART and lists its next step, checked
  by the policy. On the other five molecules none of the 184 saved D3 questions has such a pair, and their prompts are
  the package's, byte for byte.

Two runs each with qwen4 and Opus, dev profile, side by side, all with `no_stand_in_near_180` (RC26). Code: commit
`6c8c833` with the candidates. Data: `/local/pcardona/shaker_agent_work/phase4/comparison1/`, `held_apart/` and `swap/`.
qwen4's two `swap` runs asked the same model on `grace` (the GPU here was taken); the simulations ran here.

## Results

| | failing terms by iteration (x = crash) | itp to use: failing, mean OC | label |
|---|---|---|---|
| **exempt_pair** | | | |
| qwen4 run 1 | 27 26 22 21 20 22 17 12 12 17 | 12, 0.744 | not_acceptable |
| qwen4 run 2 | 27 27 23 20 17 16 x 16 14 13 | 13, 0.735 | not_acceptable |
| Opus run 1 | 27 27 22 8 9 7 6 7 3 0 | 0, 0.803 | **accepted_with_caveats** |
| Opus run 2 | 26 27 24 11 10 7 9 5 5 0 | 0, 0.804 | **accepted_with_caveats** |
| **held_apart** | | | |
| qwen4 run 1 | 27 27 25 11 8 8 10 9 17 15 | 8, 0.777 | not_acceptable |
| qwen4 run 2 | 27 27 25 12 10 6 6 10 11 10 | 6, 0.778 | not_acceptable |
| Opus run 1 | 26 26 24 11 7 7 7 6 10 10 | 6, 0.779 | not_acceptable |
| Opus run 2 | 27 27 21 12 8 7 7 6 5 1 | 1, 0.814 | not_acceptable |
| **held_apart + swap** | | | |
| qwen4 run 1 | 26 25 21 12 6 4 4 2 1 1 | 1, 0.798 | not_acceptable |
| qwen4 run 2 | 27 27 24 14 10 7 0 0 | 0, 0.795 | **accepted_with_caveats** |
| Opus run 1 | 28 27 23 8 6 2 0 | 0, 0.806 | **accepted_with_caveats** |
| Opus run 2 | 27 27 22 12 8 3 1 2 0 | 0, 0.792 | **accepted_with_caveats** |

Before, with neither (five runs per model): qwen4 12–15 failing, mean OC 0.715–0.734; Opus 9–15, 0.716–0.754; all
`not_acceptable`. The RulesDecider: 13, 0.660.

- **The pair matters:** in the ten runs that gave it the angle at iteration 3 and the bond at 4, the failing terms fell
  from 21–25 to 8–14 in that step.
- **The text works for Opus, not for qwen4.** qwen4 weighed the pair's angle against a skip-bead angle that excludes it,
  and took the one marked FAILING; later it called the pair the key one, but found no action listed for it.
- **`held_apart` works for both:** all eight runs with it took the angle and the bond at once. Alone, it gave qwen4 its
  best TPP runs until then, but no pass.
- **`exempt_pair`'s two passes came at iteration 10, the limit;** with `held_apart` and `swap` the passes came at 7, 7
  and 9.

## What still fails: the THA1–P1 end

With the pair fixed, the runs of the first two arms have the same terms left: THA1–P1 is held too close (5.4 Å, AA
6.2 Å), and with it fail THA1–P2, A22, A24 and D06. What fixes it is a swap, then a bond: remove the chain angles A07
and A08, whose geometry 1-3 bonds already hold, and D06, and add the skip-bead angle A22 across the pair; then the 1-3
bond THA1–P1.

| | runs | failing terms |
|---|---|---|
| swap, then the bond | 2 (the two that passed) | 6→7→3, 5→5→0 |
| swap at iteration 10, no time for the bond | 1 | 5→1 |
| D06 removed without the swap, with other dihedrals | 3 | 6→10, 6→10, 9→17 |
| neither | the other 16 of the 22 TPP runs with a model until then | – |

The digest said only that A22 is refused because of A07 and A08, and the models took that as the end: they softened the
angles around it for up to three iterations, or removed the dihedral alone.

## The crash with RC26 on

qwen4's run 2 with `exempt_pair` crashed at iteration 7. A 1-3 bond stood in for A05, which was at mean + 3 sd 155° when
the dihedral D01 was added, under the 160° limit, and drifted to 166° before the crash. The cause isn't confirmed: the
crash frames don't show A05 near 180°, and later iterations were stable with it at 168–173°. So the evidence for 160° is
weaker than RC26 says. One of the 14 TPP runs with RC26 crashed, counting
the four below.

## The candidate `swap`

Code lists the whole swap for a failing pair or angle without an allowed action (`variants.py`):
- only if 1-3 bonds already hold the geometry of every chain angle it removes;
- a dihedral through a removed angle that reaches 140° in AA goes too, as in the runs that passed: RC26 reads the last
  run, where the angle's own term still held it;
- not if it costs a dihedral that the run reproduces (it would for 1MNA), nor while a pair is held apart without its
  bond.

On 356 saved D3 questions it lists a swap in 35 of TPP's 172 and in none of the other molecules', whose prompts stay the
package's. The policy accepts every swap, alone and with the others of its question. The conditions were set on TPP and
1MNA; no other molecule has tested them.

**Replay** (24 saved questions where the run hadn't swapped): Opus gave the whole swap in 24, qwen4 in 23. No answer was
refused. After the simulations the text lost a clause that only holds for TPP ("in earlier runs neither fixed such
terms"), and the same questions gave the same counts. In both replays qwen4's other answer made two swaps in one step
and left D06 in: its diagnosis says that D06 goes, but its list has A09 twice instead. The policy accepts such a step.

**Simulations** (the four runs in the table, with `held_apart` and RC26):
- Every step that was offered a swap took one, 8 of the 10 listed in all, each whole, D06 included. The swap across
  THA1–P1 came at iteration 5 or 6 and the bond at the next one, in all four. Of the 22 earlier TPP runs with a model,
  two did both.
- No crash, no refused step, and the reruns of the three accepted runs passed.
- **What is left is D03 (PYR2-PYR1-PYR3-THA1), near the limit of 0.65 in every run:** 0.655, 0.674 and 0.665 in the
  three that passed, 0.639 in the one that didn't. As a proper it scored 0.42 to 0.67. qwen4's run 1 added it at
  iteration 6 and removed it at 9, after which it can't come back (S16) and its alternative is refused, so the last step
  had nothing for it. A pass or a fail here is within the runs' spread.
- The three candidates ran together, on the molecule they were made for, twice per model. The runs don't show what each
  adds, except that `held_apart` with RC26 passed in 0 of 4.

## When a pair is HELD APART

The test is CG mean − AA mean > AA standard deviation, for an exempt close pair joined through one bead. A stricter one,
that the CG mean also lies beyond the farthest AA peak, was checked on 382 saved D3 questions (the four `swap` runs
included) and not taken:

| pair | AA mean ± sd | AA peaks | median CG mean when marked | marks | with the stricter test |
|---|---|---|---|---|---|
| P15 PYR3–THA2 | 3.27 ± 0.29 Å | 3.1 (89 %), 3.9 (11 %) | 4.44 Å | 136 | 136 |
| P09 PYR2–THA1 | 4.31 ± 0.63 Å | 3.9 (76 %), 5.3 (24 %) | 5.11 Å | 105 | 20 |

- P09's mark is right: the run sits near the minor peak and misses the main one. In the runs with the marks its angle
  and 1-3 bond brought its OC from 0.37 to 0.53–0.60.
- The five runs that passed gave both pairs a 1-3 bond, as did five that didn't pass.
- At most half of any distribution lies one standard deviation or more above its mean, so a marked pair is further apart
  than at least half of the AA frames.
- 1MNA and LTRP also have a close pair held too far apart (13 and 14 questions), but there it counts in C3, so it is
  marked FAILING already.
