# MolTriage
### A scaffold-aware molecular discovery prediction service with uncertainty and abstention

MolTriage estimates experimentally measured hydration free energies from molecular structures, reports uncertainty intervals, and flags unfamiliar chemistry for review. It is an engineering and applied-science portfolio project, not a clinical system or new theoretical conformal method.

![Held-out FreeSolv evaluation](results/freesolv-seed42/evaluation.png)

## Why this project exists

A low average error can conceal unsafe predictions on unfamiliar scaffolds. The project integrates cheminformatics, chemically grouped train/validation/calibration/test splits, physical baselines, distance-adaptive split conformal prediction, group-level calibration and a validation-derived abstention policy in a deployable Python service. The technical contribution is the **combined, auditable workflow** rather than a claim that these component methods are novel.

### Architecture

```text
SMILES → RDKit canonicalization → scaffold key + descriptors + Morgan FP
                  ↓
        scaffold-group disjoint split
       train | validation | calibration | test
         ↓          ↓            ↓          ↓
   Ridge & RF   pick model   conformal    locked audit
   + mean       + set AD     quantiles    + reference
         └─────────── versioned model bundle ─────────┘
                            ↓
              CLI / REST API → estimate + interval + status
```

## Quick start

Python 3.11+ and CPU only. The original project code is MIT-licensed; data are separate.

```bash
python -m venv .venv
source .venv/bin/activate
python -m pip install -e ".[test]"
moltriage download --dataset freesolv --out data/freesolv.txt
moltriage train --dataset freesolv --data data/freesolv.txt --out models/run42
moltriage report --run models/run42
moltriage predict --bundle models/run42/bundle.joblib 'CCO'
python -m pytest -q
```

A reproducible five-seed experiment:

```bash
python scripts/repeated_benchmark.py --data data/freesolv.txt --output models/repeated
```

Optional ESOL import (read the separate data terms in [data card](docs/DATA_CARD.md) first):

```bash
moltriage download --dataset esol --out data/esol.csv
moltriage train --dataset esol --data data/esol.csv --out models/esol
```

### Serving

```bash
export MOLTRIAGE_BUNDLE=models/run42/bundle.joblib
uvicorn moltriage.api:app --host 127.0.0.1 --port 8000
curl http://127.0.0.1:8000/health
curl -X POST http://127.0.0.1:8000/predict -H 'Content-Type: application/json' -d '{"smiles":"CCO"}'
```

The generated Swagger UI is at http://127.0.0.1:8000/docs. Docker packaging is supplied:

```bash
docker build -t moltriage .
docker run --rm -p 127.0.0.1:8000:8000 -v "$PWD/models/run42:/models:ro" moltriage
```

Only load locally generated, trusted joblib bundles. Pickle-based model formats are executable and must never be accepted from clients. The API does not include authentication or authorization for public deployment.

## Measured results

FreeSolv v0.52, 642 source records; 604 single-component, uncharged-at-every-atom structures retained by the current input policy. Target: experimental hydration free energy (kcal/mol). No experimental uncertainties or GAFF values are used as model inputs. Five fixed split seeds (initial seed 42 plus four robustness runs), no held-out test tuning. These runs share molecules across independent splits and do not provide independent confidence intervals.

| Point model | Seed 42 test RMSE | Five-seed mean test RMSE |
|---|---:|---:|
| Training mean | 4.727 | 3.091 |
| Published GAFF reference† | 1.730 | 1.454 |
| Ridge descriptors | **1.648** | **1.386** |
| Random forest descriptors + fingerprints | 2.456 | 1.856 |

†GAFF is an externally derived physical simulation reference, not trained on these splits; this is contextual comparison, not a strictly matched ML baseline. RF won the validation split on seed 42 but did not win on its test split. No retrospective model switch was made.

**Selected-model uncertainty, nominal 90%** (five-seed mean ± sample SD):

| Calibration | Molecule coverage | All members of scaffold | Average interval width (kcal/mol) |
|---|---:|---:|---:|
| Global | 89.0% ± 8.6 pp | 77.1% ± 13.2 pp | 5.07 |
| Similarity adaptive | 89.7% ± 6.4 pp | 73.3% ± 14.1 pp | 4.85 |
| Scaffold maximum | 95.6% ± 6.0 pp | 91.4% ± 8.5 pp | 7.67 |

The adaptive method does not consistently beat global calibration across every metric. Group-max intervals improve group-level simultaneous coverage in this experiment at the cost of extra width. Empirical test acceptance averaged 84.0%, with accepted MAE 1.040 vs abstained MAE 1.207. This is diagnostic evidence and does **not** guarantee reliable selective performance on other datasets.

Seed 42 had 91 test molecules across 21 scaffold groups. Global/adaptive/group-max coverage: 78.0%, 91.2%, 94.5%; interval widths: 3.81, 4.95, 6.71 kcal/mol. Acceptance: 72.5%, accepted MAE 1.052 vs abstained 2.014. All exact metrics and manifests are retained in `results/`.

## What is verified

- Deterministic, scaffold-disjoint train, validation, calibration and test assignment.
- RDKit descriptors, canonicalization and binary Tanimoto similarity.
- Finite-sample conformal rank, validated group maximum and report calculations.
- 14 unit/integration tests passed, including actual serialized-model API inference.
- CPU training and reporting were run on a real public molecular-property benchmark.

See the [methodology](docs/METHOD.md), [model card](docs/MODEL_CARD.md), and [data card](docs/DATA_CARD.md). The Docker image and remote GitHub Actions have not yet been run in this environment. Graph neural networks, temporal splits, independent assay replication, and production auth/monitoring remain planned rather than implemented.

## License and authorship

MIT for newly written project code and documentation; third-party data remain under their respective terms. See `data/LICENSE-FreeSolv.txt`. This project was developed with AI coding assistance; its scientific and software claims are limited to the reproducible evidence shown here. See the methodology for references and limitations.
