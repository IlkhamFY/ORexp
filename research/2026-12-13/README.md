# ORexp: transfer between articles

[VERIFIED] [Report, decision rules and proposed edits](REPORT.md) · [tables](results/) · [AI audit candidates](audit/) · [figures](figures/). The primary comparison uses v0.3 public outcomes; see `results/inputs.csv` for SHA-256 hashes and `../..` for the original evaluator. This is research code, not a replacement release.

Run from this directory in the ORexp checkout. Use a fresh working directory for a new environment. Keep the ignored `cache/` to resume the same analysis; the similarity caches alone use about 3.6 GB. Commands overwrite generated tables. Use Python 3.12 on Linux, the pinned versions and a single thread per worker:

```bash
python3.12 -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
export OREXP_DATA="$PWD/cache/release" HF_HUB_DISABLE_XET=1
python code/inputs.py        # public download, revision guard and checksum manifests
python code/sample.py        # cohort, Tanimoto cache, sampling.csv, sample.csv and private local inputs
python code/reproduce.py     # upstream evaluator, models, instances, exclusions and OOF scores
python code/checks.py        # population crosswalk, random partners, conditions and replicate AI audit
python code/neighbors.py     # independent 5-NN, series and matched-pool results
python code/strata.py        # subgroup, restriction, support and within-group tables
python code/stability.py     # low-support sensitivity across all five repeats
python code/alignment.py     # oriented ligand model and mirror-even control
python code/validate.py      # matched linear comparator, repeated folds, time and pair tests
python code/context.py       # orientation and query-specific anchor contrasts
python code/panels.py        # one shared anchor panel per article
python code/stereo.py        # stereo_features.py descriptors, parity checks and relative signs
python code/volume.py        # public sensitivity to training article count
python code/quality_ai.py    # record AI audit tables and fixed-score MAE sensitivity
python code/audit_pairs.py   # same-sign AI audit; add --check-sources to check PMC OA PDFs in memory
python code/cases.py         # confident-error AI audit; available snippets stay in cache only
python code/references.py    # read-only DOI, metadata and proceedings checks
python code/figures.py       # 300 dpi PNGs, paper-width PDFs and gallery source IDs
python code/h3_qc.py         # QC of the supplied calculations, no chemistry executables needed
python code/response.py      # matched physics scores, conditional hybrid gate
python code/h3_array_test.py # offline job dispatch, collision, resume and aggregation tests
python code/verify.py        # weighted-rank, fold, outcome, AI audit, response and graphics checks
```

[VERIFIED] `stats_or.py` supplies paired cluster intervals. `results/instances.csv` uses test appearances; `results/support.csv` and `alignment.csv` use repeat 0 pooled out-of-fold scores. Do not substitute one for the other.

To recalculate the physics instead of scoring the supplied outputs, use the Linux x86-64 sequence in [section 4](REPORT.md#4-findings) before `h3_qc.py`. `h3_install.sh` verifies upstream downloads, `h3_gate.py` checks the six reference structures and reflected responses, `h3_engine.py` implements the calculation, `h3_run.py` checkpoints the frozen prefix and `h3_ethanol.py` completes the ethanol solvent pass. `h3_timing.json` records the original shell timings, not regenerated metrics. `h3.sbatch`, `h3_array.py` and `control.py` implement the separate Nibi controls and their paired comparisons in [section 10](REPORT.md#10-nibi-job-specifications).

[VERIFIED] The MIT code licence does not relicense article data or external software. Observe the release `NOTICE`, row-specific licences and the academic-use notice for the response tools. No withheld outcomes, upstream executables, manuscript source or article excerpts are included.
