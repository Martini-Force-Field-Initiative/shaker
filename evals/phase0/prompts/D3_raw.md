# Decision: diagnose and fix (iteration 3 onward)

Propose the changes for the next run: one logical group (terms on the same bead or neighbouring beads,
or one kind of fix applied together). Prefer, in this order:
1. Missing term: a failing term that is stiff in AA gets its term (an angle; a dihedral only when both
   its angles are present). A close 1-3 pair pulled together gets the angle spanning it; a 1-3 bond only
   if that angle is present and still fails, or its k was capped.
2. Systematic offset: shift_ref on a parameterized term whose CG mean is off (code shifts by the offset).
3. Width mismatch: scale_k (code scales k by (σ_CG/σ_AA)²; angle k is capped at 250).
4. Instability, only after a run that crashed or had LINCS warnings: set_type10 on an angle a dihedral
   runs through.

Rules (apply them to the data yourself):
- A term blocks stopping when it is unimodal (no "multimodal" hint) and its OC is "bad" or its CG mean
  is off. Multimodal terms need no fix; don't chase their overlap.
- Never add an angle whose three bead pairs are all constraints (a bond on any side doesn't count).
- No dihedral without both its angles (or a 1-3 bond replacing one). Proper dihedrals only when the AA
  torsion has clear peaks: the sd of its widest peak (listed in the hints) is below 40° (60° is the hard
  limit, and 40–60° only from iteration 4). Don't judge by the sd of the whole torsion.
- Code sets the angle types: an angle that reaches 140° in AA becomes type 10 when a dihedral runs
  through it, and type 1 again when none does (counting this round's removals and additions). Either
  switch estimates the angle again from AA, so don't correct that angle in the same step.
- shift_ref only on a term whose CG mean is off; scale_k needs a term with a single k (not a constraint
  or a multi-term proper); an angle already at k 250 can't be made stiffer.
- At most 4 constraints per bead.
- Exclusions are a last resort: only after an angle and a 1-3 bond were both tried for that pair.
- Never change bond lengths to fix SASA.
- Use "no_change" (target "none") only if nothing should change.
- Open objections (if the data lists any): resolve each one in "objection_resolutions" using its
  evidence: "acted" (one of your actions this round changes that term itself), "dismissed" (the evidence shows
  it doesn't hold), or "keep_open" (not enough evidence yet). An objection never overrides a rule: if
  the policy doesn't allow the change it asks for, don't make it.

Actions: add_angle, add_proper, add_improper (target a candidate id not in the topology), add_1_3_bond
(target a non-neighbour pair id), shift_ref, scale_k, set_type10, remove_term (target a term in the
topology), add_exclusion (target a pair id), no_change.

Output (the JSON, or the tool arguments): {"diagnosis": one or two sentences, "actions": [{"action", "target", "reason"}, ...]},
plus "objection_resolutions": [{"id", "resolution", "reason"}, ...] when objections are open.
