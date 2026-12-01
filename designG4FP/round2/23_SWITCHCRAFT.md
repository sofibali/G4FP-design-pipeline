# SwitchCraft: what to take, what to leave

Read 30 November 2026 from arXiv:2605.31236v1, "SwitchCraft: A Programmatic
Framework for Designing State-Switching Proteins" (Jing, Bafna et al., MIT
CSAIL / Berger lab + Klivans, posted 29 May 2026; ICML 2026).
Code: `github.com/bjing2016/switchcraft`, license not stated in the paper.

**Why it is in this folder.** Section 4.6 of that paper is our architecture:
a de novo ligand-responsive conformational switch joined to a cpGFP reporter,
selected by whether the chromophore environment changes between apo and holo.
It is the closest published analogue to `21_HINGE_LOOP_DESIGN.md`. Nothing in
it was ever made in a lab.

**Sourcing caveat.** The paper was read in two passes covering roughly 80k of
its 90k characters verbatim. The tail, including Appendix B.7 (the only wet-lab
section), came back as a model summary, and two passes disagreed about B.7's
target (Ca2+/Top7 vs Zn2+/PD-L1). Everything below §4 is from verbatim text.
Treat B.7 as unverified.

---

## 1. How it works, in one paragraph

Boltz-1 is frozen and used as a differentiable scoring function, not as a
generator. The free variable is a matrix of sequence logits `z` (20 x L). Each
step runs a full Boltz-1 forward pass on `z` once per state, evaluates losses on
the distograms, and backpropagates into `z`. 240 steps, then read off the argmax.
One trajectory yields one sequence, so their 13,858 designs are 13,858
independent runs from different random starts. There is no MPNN step and no
learned distribution over sequences anywhere in the method.

This is the inversion/hallucination family (AF hallucination, BoltzDesign1), not
the generator family (RFdiffusion, RFD4-Proteina). The two are complementary
levers, not competitors.

---

## 2. Problems with the optimization loop

**2.1 It optimizes into a metric we have already measured as unreliable.**
This is the serious one. Our own round-1 result (`17_ROUND2_DESIGN.md`, the sixth result)
found Boltz-2 ipSAE ranked 30 measured binders *below a coin flip*. If a
predictor's confidence does not correlate with reality under ordinary sampling,
descending its gradient is worse, not better: gradient descent locates the
adversarial corner of a bad metric far more efficiently than random sampling
stumbles into it. Their 44 in-silico hits were never synthesised, so nothing in
the paper tests this.

**2.2 Diversity is bought with restarts, not sampled.**
Every design is a fresh 240-step optimization from a Gumbel-softmax random init.
There is no cheap way to get the 50th design once you have the 49th. Cost scales
strictly linearly with the number of designs, unlike a generator.

**2.3 The compute is large and the paper does not report it.**
Roughly 480 Boltz-1 forward *and backward* passes per two-state design
(240 steps x 2 states), times 13,858 designs. Backward through a structure
predictor costs several times forward. Order of magnitude that is thousands of
GPU-hours. The paper gives no GPU type, no wall clock, no batch size. The
omission is conspicuous. Against our measured anchors
(`designg4fp-compute-anchors`), this is not runnable at our scale.

**2.4 The intermediate states are chemically meaningless.**
For most of the trajectory Boltz-1 is fed a soft blend of amino acids at each
position, annealed to one-hot only at the end (tau 0.5 -> 0.005, straight-through
estimator, last 10 steps hard). The network is being evaluated far off its
training distribution for ~95% of the optimization.

**2.5 No quadruplex, same as RFD4.**
DNA appears only as a fixed duplex effector, one sequence (`GAATTC`), as context.
The biosensor workflow is stated as being for "arbitrary small molecules";
only SAM, cGMP and ATP were designed. Two independent generators now share this
blind spot, which makes it a property of the training data rather than a quirk
of one tool. It strengthens the case for pinning the G4 conformation.

**2.6 Their own stated limits.** The paper says "success rates remain low in
absolute terms," and flags that some designs "involved rearrangements that
appeared implausible without unbinding and rebinding."

---

## 3. Benefits: the scoring ideas worth having

These are separable from the optimization loop. All of them can be applied to
designs produced by anything, including RFD4-Proteina.

**3.1 Dihedral-change insertion-site selection (App. A.4.2, Alg. 3). The best
idea in the paper.** Instead of guessing where to put the reporter, compute it:

1. Build `delta` (N designs x L residues) of backbone dihedral change apo -> holo.
2. Per residue, take the median over designs: `m_i`.
3. Keep candidates with `m_i >= delta_min`.
4. Sort descending by `m_i`.
5. Greedily accept site `i` only if `|i - j| >= d_min` for every site `j`
   already chosen. Stop at `k` sites.

This is the principled version of the "fix one insertion site" decision recorded
in `22_RFD4_INPUT_SPEC.md` §14, and it applies directly to the Rap1 440-460
hinge once an apo/holo ensemble exists. Attributed to Marvin et al. 2011.
*Not given in the paper:* `delta_min`, `d_min`, `k`, or which dihedrals (phi/psi/
omega) are used. We would have to calibrate those ourselves.

**3.2 A chromophore-contact delta as a free gate.** They screen the co-folded
cpGFP construct for "significant changes in chromophore contacts" between states.
We have dPAE and dpLDDT gates; a contact-count delta on the chromophore is a
third, costs nothing once both states are folded, and measures something closer
to the actual readout than either.

**3.3 Their filter thresholds, as a sanity reference.** Effector iPTM > 0.8;
intra-state RMSD <= 1.5 A and mean pLDDT > 0.8 in *both* states; cross-state
RMSD > 3 A; radius of gyration <= 22 A. The cross-state RMSD floor and the
both-states requirement are the structurally important pair: they refuse both the
rigid binder and the design that is only confident in one state.

**3.4 A single-residue transmission mechanism, independently arrived at.**
Their SAM design moves Glu74 14.7 A away from the chromophore, modelled on the
nicotine sensor (Glu78, 14.1 A, PDB 7S7U / 7S7V). Ours is one tyrosine into the
barrel hole. Same architecture, opposite sign: theirs relieves quenching, ours
stabilises. Useful as a precedent that one residue is enough to carry a switch.

**3.5 The JSD-between-distograms conformational-change loss.** Worth knowing as
a *metric* even if we never optimize it: a divergence between the two states'
predicted distance distributions is a sharper statement of "these are different
conformations" than a cross-state RMSD, and it needs no superposition — the same
property that made dPAE the right switch gate.

---

## 4. Use vs too costly

| Item | Verdict | Why |
|---|---|---|
| Dihedral-change insertion-site algorithm | **Use** | Pure post-processing on an apo/holo ensemble we need anyway. No new dependency. Thresholds need calibrating. |
| Chromophore-contact delta gate | **Use** | Free once both states are folded. Third independent switch gate. |
| Their filter thresholds as a reference | **Use** | Costs nothing; the cross-state RMSD floor + both-states confidence pair is sound. |
| Cross-state distogram JSD as a reported metric | **Consider** | Cheap if distograms are retained. Superposition-free, like dPAE. Not yet validated on anything we have measured. |
| Topology: cpGFP inserted into the switch | **Reject, but argue it** | We insert the switch loop into the barrel wall (NCaMP7-like). Theirs is the easier build and the weaker transmission. A reviewer who knows this paper will ask why; `21_HINGE_LOOP_DESIGN.md` should answer it explicitly. |
| The gradient optimization loop itself | **Too costly, and risky** | Thousands of GPU-hours (§2.3) on hardware we do not have, optimizing into a metric we measured below chance (§2.1). |
| Running SwitchCraft as our round-2 generator | **No** | No quadruplex support (§2.5); replaces RFD4-Proteina with a method that has strictly less nucleic-acid coverage and strictly more compute. |
| Their SAM/cGMP/ATP designs as prior art | **No** | In silico only. Does not displace G4-Flame (`g4fp-prior-art-g4flame`) as the experimental prior art. |

---

## 5. What this changes in the round-2 plan

Nothing structural. The generator stays RFD4-Proteina and the architecture stays
the Rap1 hinge with a barrel-wall insertion loop. Three additions:

1. Add the chromophore-contact delta to the gate list in
   `21_HINGE_LOOP_DESIGN.md` §5.
2. When the Rap1 apo/holo ensemble finally runs, score insertion sites by
   §3.1 rather than fixing one by hand — this softens the risk recorded in
   `22_RFD4_INPUT_SPEC.md` §14 ("fixing the insertion site bets the batch on a
   single position being transmissive").
3. Add one paragraph to `21_HINGE_LOOP_DESIGN.md` defending the inverted
   topology against theirs.

**Yield figure worth carrying:** 13,858 -> 89 structural pass (0.64%) -> 44
chromophore-modulation pass (denominator unstated in the paper). That is the
only published end-to-end number for de novo switch-plus-reporter design, and it
is in silico. Useful for the forecast in `17_forecast_denovo.csv`; not useful as
a success rate.
