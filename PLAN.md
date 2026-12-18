# project-shell-fold — plan

Finding OsHV-1 × *Magallana gigas* protein–protein interactions by co-folding, to get
priming targets for oyster seed and broodstock that are more specific than poly(I:C).

Framework borrowed from the sea louse × salmon campaign
([tumbling-oysters post 101](https://sr320.github.io/tumbling-oysters/posts/101-caligus-ppi-v2/)),
including the parts of it that went wrong.

---

## 1. Why this project

The lab already primes oysters. Under USDA 2022-70007-38284, broodstock and 20–30 mm seed
were exposed to poly(I:C) and followed into the field. The result was real but narrow:
offspring of primed broodstock grew about 7% faster and shifted their thermal and metabolic
response, while directly primed seed showed **neutral field growth and neutral field
survival**.

That is the problem worth attacking. Poly(I:C) is a generic dsRNA mimic — it pushes on an
entire sensing axis and hopes something downstream is the right thing. If we knew *which*
oyster proteins OsHV-1 actually touches, priming could aim at those instead.

Nobody can look that up, because **OsHV-1 is unannotated**. The reference genome
(`NC_005881.2`, 207,439 bp) has 127 CDS, and every single product name is `ORFnn`. There is
no "DNA polymerase", no "glycoprotein B", no inhibitor of anything. Sequence similarity has
had twenty years and returned essentially nothing, because malacoherpesviruses are far from
every well-studied herpesvirus.

So: read function off the fold, then test contact by co-folding.

## 2. What phase 0 already establishes

Run, committed, and on the dashboard.

| | |
|---|---|
| OsHV-1 CDS features | 127 |
| Unique proteins after collapsing inverted repeats | **116** |
| Repeat-duplicated ORFs | ORF1–4, ORF116–122 (11 copies) |
| Products carrying any functional annotation | **0 of 116** |
| Median / max length | 310 aa / 1,878 aa |
| Viral proteins over 700 aa (need domain splitting) | 20 |
| Oyster genes (`GCF_963853765.1`, RS_2024_06) | 26,073 |
| Host panel, foldable | **598** across 12 axes |
| Host panel, held over 700 aa for domain splitting | 346 |
| All-vs-all pairs if we were reckless | 3,024,468 |

Two findings fell out of building the panel, and both changed the design:

- **Collapsing oyster isoforms by product name is wrong.** 56 proteins are named
  "baculoviral IAP repeat-containing protein …" across many different genes. Keying on the
  name fused them and lost the IAP expansion — one of the target sets this screen exists to
  reach. The panel now maps proteins to genes through the RefSeq feature table, which
  reproduces NCBI's 26,073 exactly.
- **The poly(I:C) axis has zero foldable members.** Every one of the 12 matched
  Dicer/Argonaute/helicase genes is over 700 aa. The axis that connects this project to the
  lab's priming work can only enter the screen as Merizo domains. If phase 2 fails there, the
  poly(I:C) link is not testable by co-folding, and that is worth knowing early.

## 3. The denominator problem, and the rule that answers it

Round 1 of the sea louse campaign screened 505 sequence-selected pairs and got 8 strong
calls — a 1.58% pass rate against 1.25% for random pairs. One-sided Fisher p = 0.65. The
selection had bought nothing, and there was no way to tell, because the comparison was
built after the fact.

116 viral × 598 panel is 69,368 pairs and the allocation buys a few thousand. Something has
to choose. The rule here is declared before any GPU runs:

1. The host panel is **written down in `data/host_panel.yaml` before phase 0**, as 12 axes
   with a stated reason each, matched on RefSeq product keywords and gene symbols.
2. Each axis is **capped** (40–120). Uncapped, the ubiquitin axis alone matched 855 genes
   and would have taken 60% of the panel, making the pathway-matched arm a test of one axis.
   Everything matched stays in the table with `in_screen=0`; the cap only decides what folds.
3. The panel is **frozen at the phase 2 commit**. Nothing is added once scores exist.
4. Every arm runs against a **random grid and a shuffled control**, in the same campaign, at
   the same settings — not a comparison assembled afterwards.

## 4. Phases

| Phase | What runs | Where |
|---|---|---|
| 0 | Fetch, collapse repeats, build panel | laptop |
| 1 | ESMFold over 116 viral proteins, AF2 rescue under pLDDT 75 | 1× a40, `ckpt-all` |
| 2 | Merizo domains, GPU Foldseek vs PDB / AFDB50 / **BFVD** / CATH50 → fold-family calls | 1× a40, `ckpt-all` |
| 3 | Size the six arms, build the campaign bundle | laptop |
| 4 | One MSA per unique chain | **laptop — the long pole** |
| 5 | Boltz-2 campaign, seed 1, six arms | 32× a40, `ckpt-all` |
| 6 | Calibration, calling, seed 2–3 stability | laptop |
| 7 | Priming-target ranking | laptop |

**The bottleneck is not the GPUs.** Checkpoint GPU time is free, so the campaign is sized by
the science rather than by an allowance: ~2,400 pairs is about 145 A40-hours, which is ~4.5 h
wall across 32 concurrent tasks. The alignments that feed it take ~17 h on a laptop. Phase 4
is the schedule.

**Phase 2 is the hinge.** BFVD is the viral fold database; a malacoherpesvirus protein with
no sequence relative may still land on a herpesvirus fold. Those calls are what make a
fold-matched co-folding arm possible at all. Without them there is only the axis-matched arm,
and the screen is weaker.

## 5. The co-folding campaign

Boltz-2 2.2.1, one seed for the primary call. Six arms:

| Arm | Definition | Purpose |
|---|---|---|
| **F1** | viral × host panel, fold-family matched (from phase 2) | the hypothesis |
| **F2** | viral × host panel, axis-matched but not fold-matched | is fold matching doing work? |
| **R1** | grid: 48 viral × 16 background host genes | background rate |
| **R2** | random sample of all panel pairs | panel-level background |
| **C** | shuffled viral chain | metric floor |
| **P** | solved PDB complexes, re-folded | **what a true interface scores** |

**P is not optional.** The negative arms can only say what noise looks like; a threshold needs
both ends. Each candidate has to be opened and checked to contain both partners, because
deposit titles lie — PDB 3FPT is titled as an Evasin-1/CCL3 complex but contains only
Evasin-1. `data/positive_controls.tsv` is currently empty, and `02_pair_design.py` says so
loudly rather than quietly running a campaign that cannot be calibrated.

R1 is a **grid rather than a sample** for the same reason the louse campaign used one:
alignments are per chain, so 48 + 16 = 64 alignments buy 768 runs. It also means confidence
intervals cluster on viral chains, not pairs, which is the honest unit — 32 hits from one
viral protein is one finding, not 32.

**Sizing is a prior until one real pair is timed.** Runtime follows
`t ≈ k·(20 + 0.00012·N² + 0.05·N)` seconds for N combined residues, k ≈ 1.8 for an A40. That
prior carried over directly from the louse campaign, which was already measured in A40-hours.
Before the array is let loose, one real pair is folded at production settings and the whole
manifest rescaled by measured/modelled — in the louse case that ratio was 0.60, i.e. the model
was 67% pessimistic. No special code is needed: give the runner a stride of 1
(`--task-id 0 --ntasks <total> --batch 1`).

### Surviving a preemptible queue

ckpt requeues GPU jobs every **8–9 hours regardless of preemption**, and bumps them whenever
an owner reclaims the node. DMTCP does not checkpoint GPU jobs, so resumption has to come from
the job's own structure. Three properties, all load-bearing:

1. **Strided ownership** — task *i* takes rows where `index % ntasks == i`. No shared state, no
   lock file to go stale when a task is killed mid-write.
2. **Skip-if-done** — every pass re-reads the run list and drops runs whose structure already
   exists. A requeued task loses at most the batch in flight.
3. **Write-then-rename** — outputs land on `<uid>.ext.part` and are `os.replace`'d into place,
   atomic on POSIX; the structure file is copied **last**, so its presence means the whole run
   landed.

A run that OOMs is retried once at reduced MSA depth and **flagged**. Those ran at different
settings, so they are excluded from control calibration rather than quietly pooled.

Anything whose combined length exceeds `COFOLD_MAX_TOKENS` (1,400) is cut to domains first.
This is what keeps a 1,878 aa viral protein against a 700 aa host protein from eating the
allocation by itself.

## 6. Calling, and the metrics not to trust

Thresholds are **re-derived here**, against this project's own shuffled and depth-matched
random arms. The louse numbers are a starting point and a sanity check, not a transfer.

- Call rule: **one PAE-family metric and one pLDDT-family metric** — ipSAE and interface
  pLDDT. A single metric is how a confident-looking artefact gets through.
- pDockQ2 reported alongside; pDockQ saturates and stays descriptive.
- **Buried surface area is never thresholded.** In the louse calibration it ran at AUROC
  0.351 against depth-matched random — worse than a coin, i.e. actively anti-predictive.
- MSA depth is a confound, not a feature. The random null is depth-matched before any
  AUROC is quoted.
- Seeds 2 and 3 are a **stability filter only**. The primary call stays seed 1; max-over-seeds
  promotion is reported but not used, because it promoted 0.93% of non-hits in the louse run.

Known blind spot, stated up front: co-folding cannot represent a suicide-substrate mechanism.
In the louse campaign serpins scored at background **by mechanism**, not by absence of
binding. Any oyster protease inhibitor of that class will be invisible here the same way.

## 7. From a hit to a priming target

A contact prediction is not a target. Phase 6 asks three things of every stable hit:

1. **Which axis**, and what the virus is doing to it — suppressing a defence, or depending on
   a host factor. The two imply opposite interventions.
2. **Is it primable?** An axis with a known agonist usable in a hatchery tank
   (STING agonists, poly(I:C), chaperone induction by thermal conditioning) ranks above one
   with no delivery route in seed or broodstock.
3. **Is it reachable?** A target expressed in the wrong tissue or life stage is not a
   broodstock intervention regardless of how good the interface looks.

Negative results are products here. A viral protein that neutralises an antiviral effector
*downstream* of the sensing axis is a reason **not** to prime that axis — it predicts exactly
the neutral field survival the lab already measured. That prediction is testable with animals
the project already has.

## 8. What this will and will not establish

It will produce: a fold-level functional annotation of a proteome that currently has none; a
calibrated, arm-controlled set of predicted OsHV-1–oyster contacts; and a ranked, mechanism-
tagged list of priming hypotheses.

It will not establish that any of them bind. Nothing here is observed *in vivo*. The exit from
computation is recombinant expression of the top two or three viral proteins and a binding
assay against the oyster partner — the same exit the louse campaign set for itself, and the
only thing that converts a shortlist into a target.

## 9. Risks

| Risk | Response |
|---|---|
| Phase 2 returns no confident viral fold calls | F1 arm collapses; fall back to axis-matched only, and say so |
| rna_sensing never enters the screen | the poly(I:C) link is untestable here; report it as a limitation, not a gap |
| Campaign stalls behind owner reclaims on ckpt | strided, resumable runner; Tillicum's 100 free H200-hours stay in reserve |
| No verified positive controls | `02_pair_design.py` reports an empty P arm; thresholds are not defensible without it |
| MSA generation is the schedule, not the folding | resumable and restartable; 691 chains ≈ 17 h, run overnight |
| Reference genome is not the field strain | listed as an open decision; microvariant genomes are the fix |
| Hits cluster on one viral protein | intervals cluster on viral chains, so this shows up rather than inflating |
