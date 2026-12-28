# Evaluation artifacts

Files under `freesolv-seed42` and `freesolv-repeated` include derived results on FreeSolv v0.52 by David L. Mobley and collaborators, from https://github.com/MobleyLab/FreeSolv. The upstream authors provide CC BY 4.0 to the extent possible/allowable by law, with caveats on sources (see ../docs/DATA_CARD.md and ../data/LICENSE-FreeSolv.txt). Transformations are described in the methodology.

- seed42: primary detailed run (metrics, split manifest, row-level predictions, four-panel plot).
- repeated: fixed split list, per-seed metrics and aggregate summary; executable joblib bundles are not redistributed.
- esol-summary: aggregate optional run only; raw and row-level ESOL data are excluded.

Metrics include artifact hashes referencing the actual local trained bundle. Re-running the exact versions creates a fresh local artifact; byte-identical serialization across environments is not guaranteed.
