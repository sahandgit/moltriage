# Model card: MolTriage v0.1

**Purpose:** research decision-support for small molecule hydration-energy estimation, with an optional ESOL solubility target. Intended for educational, scientific software and ML engineering evaluation.

**Not intended:** clinical decisions, drug safety or efficacy prediction, replacing experimental measurement, large proteins, salts/mixtures, ionic structures, or guarantees on out-of-distribution molecules. Hydration free energy does not alone predict binding affinity or efficacy.

**Inputs:** one connected, formally uncharged SMILES, up to 2048 characters. Output includes property units, canonical structure, scaffold, prediction, maximum fingerprint similarity to training and three intervals, plus the acceptance/abstention flag. An invalid structure returns HTTP 422.

**Models:** baseline mean, ridge descriptors and random forest with fingerprint/descriptor inputs, selected by validation RMSE. Seed 42 selects RF. Training bank and all calibration metadata are stored in the trusted local model bundle.

**Evaluation:** five grouped-split seeds on FreeSolv, point metrics, molecule/scaffold-level coverage, width and selective risk. See README for aggregate numbers and results metadata for details. Because the split is chemical-group based and size-balanced, the theoretical exchangeability needed for conformal guarantees is not established.

**Known issues:** 604 of 642 source molecules survive filtering; excluded charged resonance forms narrow applicability. The model ignores experimental uncertainty, stereochemical/3D conformers, protonation and assay conditions. Morgan fingerprints are hashed and can collide. Similarity is heuristic, not a validated biological reliability measure. The small sample and correlated repeated splits do not establish generalization beyond this dataset. Some runs show RF underperforming linear predictors.

**Deployment limits:** local CPU service, no requests logged, no authentication, rate limiting or adversarial abuse testing. Trusted artifact required; never deserialize client-supplied joblib. Docker recipe provided but not externally verified. This is a prototype, not a regulated product.

**Reproducibility:** seeded models and split policy, source and artifact digests, per-run manifests and recorded dependency versions.
