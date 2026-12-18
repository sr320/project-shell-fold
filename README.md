# project-shell-fold

Predicted protein–protein interactions between **Ostreid herpesvirus 1** (`NC_005881.2`) and
the **Pacific oyster** *Magallana* (*Crassostrea*) *gigas* (`GCF_963853765.1`), co-folded on
**UW Hyak Tillicum** (`gpu-h200`, NVIDIA H200 141 GB HBM3), to find priming targets for seed
and broodstock more specific than poly(I:C).

Method follows the sea louse × salmon campaign in
[tumbling-oysters post 101](https://sr320.github.io/tumbling-oysters/posts/101-caligus-ppi-v2/),
including the parts of it that went wrong. The full scientific plan is in [PLAN.md](PLAN.md).

## Dashboard

[**sr320.github.io/project-shell-fold**](https://sr320.github.io/project-shell-fold/) — where
each phase stands, the viral proteome, the declared host panel, what the GPU allocation buys,
and the calibration and targets as they appear. Rebuilt by `scripts/build_dashboard.py`
(`.github/workflows/pages.yml`) on every push to `main` and every three hours, so progress
mirrored to gannet shows up without a push.

- `data/phases.yaml` — edit `status` and `note` here as work moves; the dashboard reads it.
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
├── config/tillicum.env                 # srlab account, partitions, thresholds, GPU budget
├── containers/build_containers.sh      # Apptainer images, built in /tmp
├── scripts/
│   ├── 00_fetch_and_triage.py          # Phase 0: both proteomes, repeats collapsed, panel built
│   ├── 01_call_fold_families.py        # Phase 2: Foldseek hits -> one fold call per protein
│   ├── 02_pair_design.py               # Phase 3: fit cost model, size campaign to budget
│   ├── 03_score_cofolds.py             # Phase 5: calibrate on own controls, call hits
│   ├── 04_rank_priming_targets.py      # Phase 6: hits -> priming hypotheses
│   ├── build_dashboard.py              # Builds site/data.json
│   └── sync_to_gannet.py               # Mirror results/ to gannet + refresh snapshots
├── slurm/
│   ├── 01_fold_viral_proteome.sbatch   # ESMFold + AF2 rescue (1x H200, or a MIG slice)
│   ├── 02_domains_and_foldseek.sbatch  # Merizo + GPU Foldseek vs PDB/AFDB50/BFVD/CATH50
│   ├── 03_cofold_benchmark.sbatch      # ~60 timed pairs on the debug QOS
│   ├── 04_cofold_campaign.sbatch       # Boltz-2 seed 1, five arms, array %1
│   └── 05_cofold_replication.sbatch    # seeds 2-3 on hits AND arm-matched non-hits
├── data/                               # downloaded proteomes (gitignored)
└── results/                            # all pipeline output (gitignored; lives on gannet)
```

## Running it on Tillicum

1. **Check `config/tillicum.env`.** Preset for `srlab` (100 free GPU-hours; check with
   `hyakusage`), `/gpfs/projects/srlab/project-shell-fold` for code and summary tables (100 GB
   shared by the whole lab), `/gpfs/scrubbed/$USER/project-shell-fold` for containers and
   working files (purged after 60 days). Final results go to gannet.

2. **Build containers** (in `/tmp`, to avoid GPFS locks and the 10 GB home quota):
   ```bash
   bash containers/build_containers.sh
   ```

3. **Phase 0** — fast, CPU only, already run and committed:
   ```bash
   python3 scripts/00_fetch_and_triage.py
   ```

4. **Phases 1 and 2** — chained:
   ```bash
   source config/tillicum.env
   J1=$(sbatch --parsable --account="${HYAK_ACCOUNT}" slurm/01_fold_viral_proteome.sbatch)
   J2=$(sbatch --parsable --account="${HYAK_ACCOUNT}" --dependency=afterok:${J1} slurm/02_domains_and_foldseek.sbatch)
   ```

5. **Phase 3 — benchmark before committing the allocation.** This is not optional:
   ```bash
   sbatch --account="${HYAK_ACCOUNT}" slurm/03_cofold_benchmark.sbatch
   python3 scripts/02_pair_design.py
   ```
   `02_pair_design.py` fits seconds against combined residue count, trims every arm to fit
   the 100 free GPU-hours, and **refuses to emit an over-budget campaign** unless
   `CAMPAIGN_ALLOW_PAID=1`. `04_cofold_campaign.sbatch` refuses to start while the cost model
   is still provisional.

6. **Phases 4 and 5:**
   ```bash
   sbatch --account="${HYAK_ACCOUNT}" slurm/04_cofold_campaign.sbatch     # array of 10, %1
   python3 scripts/03_score_cofolds.py                                     # calibrate + call
   sbatch --account="${HYAK_ACCOUNT}" slurm/05_cofold_replication.sbatch   # seeds 2-3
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
