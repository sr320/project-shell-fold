# project-shell-fold — campaign bundle (klone ckpt)

Self-contained OsHV-1 × *M. gigas* co-folding campaign. Everything the job needs is
in this directory; the compute nodes assume nothing about the network.

## Files delivered separately

If this bundle arrived without `scripts/`, the delivery channel refuses shell and
SLURM files. Put them back like this before anything else:

| file | goes in |
|---|---|
| `array.slurm` | `scripts/` |
| `00_setup.sh` | `scripts/` |
| `make_msas.py`, `build_inputs.py`, `run_block.py`, `collect_metrics.py` | `scripts/` |

`env/` may not exist yet — `00_setup.sh` creates it.

## Order of operations

Each step says where it runs. Getting that wrong is the most common way this fails.

### 0. MSAs — ON YOUR OWN MACHINE, not klone

The long pole: roughly **30 min per 20 chains**, so budget overnight. Resumable and
restartable; chains that already have an `.a3m` are skipped.

```bash
python3 scripts/make_msas.py --bundle . --batch 20 --polite 3
ls msa/*.a3m | wc -l        # must equal manifest/chain_registry.tsv rows
```

Alignments are per *chain* and reused across every pair that chain appears in, which
is why this costs far less than the run count suggests. They are unpaired, which is
correct here: pairing matches rows by shared taxonomy ID, and no species contributes
to both the viral and the oyster side.

### 1. Ship it — RUN ON YOUR MACHINE

`rsync` between laptop and cluster runs on the laptop. Running it on klone makes
klone SSH back to itself and hit Duo.

```bash
rsync -av --partial --progress . klone.hyak.uw.edu:/gscratch/srlab/$USER/project-shell-fold/campaign_v1/
```

`rsync`, not `scp`: it resumes, skips what is already there, and is safely re-runnable.

### 2. Set up — ON A klone LOGIN NODE

Login nodes have the network; ckpt compute nodes generally do not.

```bash
cd /gscratch/srlab/$USER/project-shell-fold/campaign_v1
bash scripts/00_setup.sh            # conda env + ~12 GB of Boltz weights
python3 scripts/build_inputs.py --bundle .
mkdir -p logs
```

`build_inputs.py` **refuses** to run on an empty `msa/`. That is deliberate: Boltz
folds single sequences without complaint and returns confident-looking structures,
so a silent single-sequence campaign is the expensive failure mode.

### 3. Time one pair before committing — ON A GPU NODE

The runtime model in `manifest/cost_model.json` is a prior, not a measurement. Fold
one real pair and rescale. No special code needed — give the runner a stride of 1:

```bash
salloc -A srlab -p ckpt-all --gpus-per-node=a40:1 -c 8 --mem=64G -t 1:00:00
cd /gscratch/srlab/$USER/project-shell-fold/campaign_v1
source "$(conda info --base)/etc/profile.d/conda.sh" && conda activate "$(cat env/ENV_PATH)"
time python3 scripts/run_block.py --bundle . --task-id 0 \
     --ntasks $(( $(wc -l < manifest/run_list.tsv) - 1 )) --batch 1 \
     --boltz boltz --cache env/boltz_cache
python3 scripts/collect_metrics.py --bundle .   # read the row; check it parses
```

Do **not** smoke-test on a login node: they are cgroup-throttled, and a CPU test
validates nothing about the CUDA path anyway.

### 4. Submit

```bash
sbatch scripts/array.slurm
squeue -u $USER -n shellfold      # by NAME; a bare squeue shows unrelated jobs
```

If `a40` is backed up: `sbatch --gpus-per-node=l40s:1 scripts/array.slurm`.
If srlab is at its CPU limit (`AssocGrpCpuLimit`): `sbatch -A <other> scripts/array.slurm`.

Once submitted, your SSH session is irrelevant — results land on disk.

### 5. Collect

```bash
python3 scripts/collect_metrics.py --bundle .    # safe to run mid-array, re-runnable
```

Post-processing is real computation: over ~2,400 structures this takes a while, so
submit it as a batch job on a CPU allocation rather than running it interactively
where an expiring allocation will kill it.

## Preemption is normal

ckpt requeues GPU jobs every 8–9 h whether or not anyone preempts them, and bumps
them when an owner reclaims a node. They requeue until `--time` expires. Nothing to
do by hand: tasks are strided, skip work that is already done, and write
atomically, so a requeued task loses at most the batch in flight.

## When a job vanishes

An empty `squeue` means **dead or finished — not finished**. In this order:

```bash
squeue -u $USER -n shellfold
sacct -j <jobid> --format=JobID,State,ExitCode,Elapsed -X | head
cat logs/shellfold_<jobid>_0.out
```

`FAILED` at `00:00:00` with a tiny log means the script died in its prologue. Each
task prints a `host=… task=… gpu=…` banner as its first act; a log that ends before
that banner never reached the work.

Note there are two same-named log directories: `logs/` is SLURM stdout,
`results/logs/` is the application log. One existing says nothing about the other.

## Reading the results

`results/metrics.tsv`. Threshold on `ipsae`, `pdockq2` and `iptm_groups`.

**Do not threshold `pdockq`.** It depends only on interface pLDDT and contact count,
saturates at 0.742, and already reads 0.728 at 50 contacts — a shuffled control has
scored its maximum. It is a descriptive column. `buried_sasa` is likewise recorded
and never thresholded.

Exclude any row with `oom_fallback=1` from control calibration: those ran at reduced
MSA depth, so they belong to a different distribution.
