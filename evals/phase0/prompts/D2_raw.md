# Decision: angles for iteration 2

Iteration 2 adds the first angles. Decide, for every candidate angle, whether to add it now.

Rules (apply them to the data yourself):
- The iteration-2 set is binding: add every "obvious" angle and nothing else. Obvious = AA sd ≤ 15°,
  unimodal, along connected beads (every candidate here is), and not already reproduced by the
  iteration-1 run (reproduced = OC ≥ 0.80 and CG mean not off); also a unimodal angle, whatever its sd,
  whose two outer beads form a close non-neighbour pair that the iteration-1 run distorts (pair OC "bad"
  or CG mean off). Multimodal angles wait for iteration 3. No dihedrals in iteration 2.
- Never add an angle whose three bead pairs are all constraints in the current topology: it is redundant.
  Only constraints count: a triangle with a bond on any side is not a constraint triangle.
- When two candidates fix the same geometry (same vertex bead, one shared outer bead, and their other
  outer beads joined by a bond or a constraint): if either is near-linear (AA mean above 150°, or
  reaching 170°), add the one further from 180°; otherwise add the stiffer one (smaller AA sd). Leave the
  other out, even if it is obvious: a second angle on the same geometry waits for iteration 3.
- A near-linear angle is fine here, as long as no dihedral is planned through it.
- If you think a rule gives the wrong answer for an angle (for example, an obvious angle you think is
  redundant), still decide as the rules say, and add an objection for that angle. Code checks it against
  the next run and a later step resolves it. Object only where you disagree with what a rule decides,
  not to explain why a rule excludes an angle. Objections are optional; most answers have none.

Output (the JSON, or the tool arguments): one entry per candidate id: {"id", "include", "reason"}, and
optionally "objections": [{"id", "code": "redundant" | "wrong_tag" | "other", "reason"}].
