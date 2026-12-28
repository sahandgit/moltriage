# Data card

## FreeSolv v0.52 (primary)

- Source: [MobleyLab/FreeSolv database.txt](https://github.com/MobleyLab/FreeSolv/blob/master/database.txt)
- Download: https://raw.githubusercontent.com/MobleyLab/FreeSolv/master/database.txt
- Version header: v0.52, June 11 2017; 642 rows in the source file.
- SHA-256 used: `2d13f095713bc39b85f85dd7b4e5483fbb12fc694bf253bb1d92a4c4d484f260`.
- Measurement: hydration free energy of neutral small molecules in water, kcal/mol. Experimental references vary among records; measured uncertainties are supplied by the dataset but not used in this model.
- Attribution: David L. Mobley and collaborators; [Mobley & Guthrie (2014), FreeSolv](https://doi.org/10.1007/s10822-014-9747-x), and [Matos et al. (2017), FreeSolv update](https://doi.org/10.1021/acs.jced.7b00104).
- License: author's [repository README](https://github.com/MobleyLab/FreeSolv) specifies data CC BY 4.0 to the extent possible/allowable by law, and notes the data are derived from multiple original sources and could have additional unknown licenses. The published license text is retained under `data/LICENSE-FreeSolv.txt`. This project's MIT code license does not override it.
- Transformations: separate canonical structure, derived scaffold, descriptors, fingerprints, prediction and split metadata. 38 entries excluded under strict input-domain policy, 604 retained. Formal-charge exclusion removes valid resonance forms such as nitro groups as well as charged molecules; this conservative choice narrows applicability and is not chemically mandatory.
- Raw source data are not redistributed with this code. Download separately and compare digest. Derived FreeSolv evaluation tables and charts include this attribution and remain subject to source data terms.

## ESOL / Delaney (optional)

- Source: [DeepChem delaney-processed.csv](https://github.com/deepchem/deepchem/blob/master/datasets/delaney-processed.csv)
- Target: measured log10 aqueous solubility in mol/L. Do not use historic model predictions as ML features.
- Original reference [Delaney (2004)](https://doi.org/10.1021/ci034243x).
- Source CSV hash in local evaluation: `8c06a76f0c6487d29ab0f903e6a7a7139f189ab3c1178f159c8be8964602f189`.
- The DeepChem distribution is public and third-party dataset documentation identifies MIT, but this does not independently establish every original measurement's redistribution rights. ESOL data and row-level derived outputs are not included in the publishable package; optional loader and aggregate results only.
- This uses an independent grouped split, not the official MoleculeNet train/test split; no direct leaderboard comparisons are made.

Synthetic test fixture in the test suite is generated from hand-authored chain structures and arbitrary labels. It tests code mechanics only and never supplies benchmark evidence.
