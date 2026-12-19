# project-shell-fold

Predicted protein–protein interactions between **Ostreid herpesvirus 1** (`NC_005881.2`) and
the **Pacific oyster** *Magallana* (*Crassostrea*) *gigas* (`GCF_963853765.1`), co-folded on
**UW Hyak klone**'s preemptible checkpoint queue (`ckpt-all`, NVIDIA A40), to find priming
targets for seed and broodstock more specific than poly(I:C).

Checkpoint GPU time is free — the account only sets preemption order — so the campaign is
sized by the science rather than by an allowance. The price is that jobs requeue every 8–9
hours whether or not anyone preempts them, which is what the runner is built around.
Tillicum (`gpu-h200`, 100 free GPU-hours) stays documented as the fallback.

Method follows the sea louse × salmon campaign in
[tumbling-oysters post 101](https://sr320.github.io/tumbling-oysters/posts/101-caligus-ppi-v2/),
including the parts of it that went wrong. The full scientific plan is in [PLAN.md](PLAN.md).

## Dashboard

[**sr320.github.io/project-shell-fold**](https://sr320.github.io/project-shell-fold/) — where
each phase stands, the viral proteome, the declared host panel, what the GPU allocation buys,
and the calibration and targets as they appear. Rebuilt by `scripts/build_dashboard.py`
(`.github/workflows/pages.yml`) on every push to `main` and every three hours, so progress
mirrored to gannet shows up without a push.

- `data/phases.yaml` — edit `status`, `summary` and `note` here as work moves; the dashboard
  reads it. Write numbers the pipeline produces as `{names}` (listed at the top of that
  file's build step, `facts` in `scripts/build_dashboard.py`) rather than typing them, so
  the prose cannot drift from the tiles; an unknown name stops the build.
- `data/host_panel.yaml` — the twelve host axes and the reason for each. **Frozen at the
  phase 2 commit**; nothing is added once scores exist.
- `metadata/phase0_snapshot.json` — committed snapshot of the gitignored phase 0 triage, so
  the Actions build shows the same numbers.
- Phases 1–6 fill in automatically once their tables exist in `results/` locally, under
  `$GANNET_URL`, or in `metadata/results_snapshot/`. Nothing on the page is typed in by hand.

Preview locally:

```bash
python3 scripts/build_dashboard.py && python3 -m http.server --directory site 8791
```

## Why fold, and why co-fold

The OsHV-1 reference has 127 CDS, and **every single product name is `ORFnn`**. No polymerase,
no glycoprotein, no inhibitor of anything. Sequence comparison has had twenty years and
returned almost nothing, because malacoherpesviruses sit far from every well-studied
herpesvirus. So function is read off the fold (phase 2), and contact is tested by co-folding
(phase 4).

The point of the exercise is practical. The lab already primes oysters with poly(I:C) under
USDA 2022-70007-38284, and the result is narrow: offspring of primed broodstock grew ~7%
faster and shifted their thermal response, while directly primed seed showed **neutral field
growth and neutral field survival**. Poly(I:C) pushes on a whole sensing axis and hopes
something downstream is the right thing. Knowing which oyster proteins OsHV-1 actually touches
would let priming aim instead.

## Phase 0 results (committed, on the dashboard)

| | |
|---|---|
| OsHV-1 CDS features | 127 |
| Unique proteins after collapsing inverted repeats | **116** (ORF1–4, ORF116–122 duplicated) |
| Carrying any functional annotation | **0 of 116** |
| Median / longest | 310 aa / 1,878 aa |
| Over 700 aa, so split to domains first | 20 |
| Oyster genes (RS_2024_06) | 26,073 |
| Host panel, foldable | **598** across 12 axes |
| Host panel, held over 700 aa for domain splitting | 346 |
| All-vs-all pairs, if we were reckless | 3,024,468 |

Two things fell out of building this and both changed the design:

- **Isoform collapse must key on GeneID, not product name.** 56 oyster proteins are named
  "baculoviral IAP repeat-containing protein …" across many genes; keying on the name fused
  them and erased the IAP expansion, one of the target sets the screen exists to reach.
- **The poly(I:C) axis has zero foldable members.** All 12 matched Dicer/Argonaute/helicase
  genes exceed 700 aa, so the axis linking this project to the lab's priming work can only
  enter as Merizo domains. If phase 2 fails there, the poly(I:C) link is not testable by
  co-folding — which is worth knowing before spending the allocation, not after.

## Directory layout

```text
project-shell-fold/
├── PLAN.md                             # the scientific plan
├── site/index.html                     # GitHub Pages dashboard (reads site/data.json)
├── data/phases.yaml                    # phase status and open decisions
├── data/host_panel.yaml                # the 12 declared host axes, with reasons and caps
├── metadata/phase0_snapshot.json       # committed triage snapshot for the Pages build
├── config/klone.env                    # PRIMARY: ckpt queue, gscratch paths, cache redirects
├── config/tillicum.env                 # fallback: H200 partitions and the 100-hour budget
├── containers/build_containers.sh      # Apptainer images, built in /tmp
├── scripts/
│   ├── 00_fetch_and_triage.py          # Phase 0: both proteomes, repeats collapsed, panel built
│   ├── 01_call_fold_families.py        # Phase 2: Foldseek hits -> one fold call per protein
│   ├── 02_pair_design.py               # Phase 3: size the arms, report wall clock and MSA load
│   ├── build_bundle.py                 # Phase 3: assemble the self-contained klone bundle
│   ├── 03_score_cofolds.py             # Phase 5: calibrate on own controls, call hits
│   ├── 04_rank_priming_targets.py      # Phase 6: hits -> priming hypotheses
│   ├── build_dashboard.py              # Builds site/data.json
│   └── sync_to_gannet.py               # Mirror results/ to gannet + refresh snapshots
├── slurm/                              # monomer phases, submitted from the repo
│   ├── 01_fold_viral_proteome.sbatch   # ESMFold + AF2 rescue on one ckpt a40
│   └── 02_domains_and_foldseek.sbatch  # Merizo + GPU Foldseek vs PDB/AFDB50/BFVD/CATH50
├── bundle_src/                         # templates copied into the campaign bundle
│   ├── README.md                       # the operating guide the bundle ships with
│   └── scripts/
│       ├── make_msas.py                # step 0, OFF-cluster: one MSA per chain
│       ├── build_inputs.py             # manifest -> Boltz YAML; refuses an empty msa/
│       ├── run_block.py                # strided, skip-if-done, write-then-rename runner
│       ├── collect_metrics.py          # interface metrics, appended atomically
│       ├── 00_setup.sh                 # conda env + weights, on a login node
│       └── array.slurm                 # the ckpt array itself
├── data/                               # downloaded proteomes (gitignored)
└── results/                            # all pipeline output (gitignored; lives on gannet)
```

## Running it on klone

klone requires Duo 2FA and offers no `publickey` auth, so nothing here can submit jobs on
your behalf. The campaign is delivered as a **self-contained bundle** that you rsync across
and launch with one `sbatch`. Each step below says where it runs; getting that wrong is the
most common way this fails.

1. **Check `config/klone.env`.** Preset for `srlab` on `ckpt-all`,
   `/gscratch/srlab/$USER/project-shell-fold` for the campaign and
   `/gscratch/scrubbed/$USER/project-shell-fold` for transient working files (21-day
   auto-delete). Every cache — conda envs, conda packages, pip, `TMPDIR` — is redirected off
   `/mmfs1/home`, where the quota is small enough that transfers fail at exactly 32 KB and
   pip dies building wheels.

2. **Phase 0** — laptop, CPU only, already run and committed:
   ```bash
   python3 scripts/00_fetch_and_triage.py
   ```

3. **Phases 1 and 2.** Two things must happen on a **login** node first, because
   both need the network and ckpt compute nodes do not have it:

   ```bash
   bash containers/build_containers.sh      # Apptainer images, skips what exists
   ```
   ```bash
   bash scripts/fetch_foldseek_dbs.sh bfvd pdb cath50
   ```
   The database fetch is tens to hundreds of GB. BFVD comes first deliberately: it is
   the viral fold database, the reason phase 2 exists, and much the smallest. AFDB50
   is ~1 TB and the screen works without it — phase 2 skips any database that is
   absent and says so, so starting with BFVD alone is a reasonable choice.

   Then submit the pair, chained, **from the repo root** (both jobs resolve
   `config/klone.env` relative to `SLURM_SUBMIT_DIR`):
   ```bash
   mkdir -p logs && J1=$(sbatch --parsable slurm/01_fold_viral_proteome.sbatch) && sbatch --dependency=afterok:${J1} slurm/02_domains_and_foldseek.sbatch
   ```
   Both are re-enterable, which matters because ckpt requeues from the top: phase 1
   skips proteins already folded, and phase 2 skips Merizo and each of the eight
   Foldseek searches independently. Searches write to `.part` and rename, so a job
   killed mid-search re-runs that search rather than trusting a truncated file.

   Phase 2 ends by writing `viral_fold_calls.tsv`. Copy it back into
   `results/phase2_foldseek/` here and re-run `scripts/02_pair_design.py` to fill the
   F1 arm.

4. **Phase 3 — design the arms and build the bundle**, on the laptop:
   ```bash
   source config/klone.env
   python3 scripts/02_pair_design.py      # six arms; reports wall clock and MSA load
   python3 scripts/build_bundle.py        # writes bundle/campaign_v1/
   ```

5. **Phase 4 — MSAs, and this is the long pole.** Run it on your own machine, not klone:
   ```bash
   python3 bundle/campaign_v1/scripts/make_msas.py --bundle bundle/campaign_v1 --batch 20
   ```
   Roughly 30 minutes per 20 chains, so ~691 chains is about **17 hours** — longer than all
   the folding it feeds. Resumable: chains with an `.a3m` are skipped, so restart it freely.

6. **Ship and set up.** `rsync` runs on *your* machine; the rest on a klone **login** node,
   which has the network that ckpt compute nodes lack:
   ```bash
   rsync -av --partial --progress bundle/campaign_v1 klone.hyak.uw.edu:/gscratch/srlab/$USER/project-shell-fold/
   ```
   ```bash
   cd /gscratch/srlab/$USER/project-shell-fold/campaign_v1
   bash scripts/00_setup.sh                          # conda env + ~12 GB of weights
   python3 scripts/build_inputs.py --bundle .        # refuses while msa/ is empty
   mkdir -p logs && sbatch scripts/array.slurm
   ```

7. **Phase 5 and 6 — collect and call:**
   ```bash
   python3 scripts/collect_metrics.py --bundle .   # safe mid-array, re-runnable
   python3 scripts/03_score_cofolds.py             # calibrate on own controls, call hits
   python3 scripts/03_score_cofolds.py                                     # re-run with stability
   python3 scripts/04_rank_priming_targets.py
   ```

7. **Send results to gannet after each phase** (login node):
   ```bash
   python3 scripts/sync_to_gannet.py --dry-run
   python3 scripts/sync_to_gannet.py
   git add metadata/ && git commit -m "Update results snapshot" && git push
   ```

## Rules this pipeline enforces in code

These are the lessons of the sea louse rounds, written where they cannot be forgotten:

- **The panel is declared before folding** (`data/host_panel.yaml`) and capped per axis.
  Uncapped, the ubiquitin axis alone matched 855 genes and would have taken 60% of the panel.
  Round 1 of the louse campaign had no such discipline and its shortlist passed at 1.58%
  against 1.25% for random — Fisher p = 0.65, i.e. the selection bought nothing.
- **A call needs one PAE-family metric and one pLDDT-family metric.** `03_score_cofolds.py`
  exits rather than emit a one-metric rule.
- **Buried surface area is never thresholded.** It scored AUROC 0.351 against depth-matched
  random in the louse calibration — anti-predictive, not merely weak. It is reported anyway.
- **The null is depth-matched.** Alignment depth is a confound; an unmatched AUROC largely
  measures how deep the alignments were.
- **Intervals bootstrap over viral chains, not pairs.** Thirty hits from one viral protein is
  one finding.
- **Seeds 2–3 are a stability filter, not a promoter.** The primary call stays seed 1.
- **Thresholds are re-derived here.** The values in `config/tillicum.env` are a starting
  point, replaced by this project's own calibration before any call.

## What this will not establish

Nothing here is a binding measurement, and nothing has been observed *in vivo*. The exit from
computation is recombinant expression of the top viral proteins and a binding assay against
the oyster partner. Co-folding also cannot represent suicide-substrate inhibition, so any
oyster protease inhibitor of that class will score at background **by mechanism** — the same
blind spot that put serpins at background in the sea louse campaign.
