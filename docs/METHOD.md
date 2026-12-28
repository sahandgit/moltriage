# Methodology and technical contribution

## Partitioning

Canonicalize SMILES and exclude invalid, disconnected or formally charged structures. Exact canonical duplicates are dropped (first observation retained; no averaging). For cyclic molecules, use atom-typed Bemis–Murcko scaffolds. Since all acyclic molecules have empty Murcko scaffolds, use their generic full connectivity graph as the group key, removing element and bond distinctions. This explicit policy prevents an oversized acyclic bucket while keeping same-topology analogs together; it is **not** the standard MoleculeNet split and still permits close similar molecules across groups.

Largest groups are assigned to train, validation, calibration and test according to relative capacity (55/15/15/15%). Equal-size groups are randomly permuted using the run seed. Group assignment uses no labels; exact scaffold group disjointness is enforced and recorded. The sorted-largest-group strategy is not an i.i.d. sample of scaffold groups. Each seed varies tie-breaks, so the five repeats are dependent and can share scaffold assignments.

## Models

Training-mean comparator; standardized eight-feature ridge (molecular weight, logP, polar surface area, donors, acceptors, rotatable bonds, rings, fraction sp3); random forest with the same descriptors and 512 radius-2 binary Morgan fingerprint bits. RF uses 160 trees and leaf size 2. This is fixed a priori. Select ridge or RF by minimum validation RMSE; do not refit on validation or calibration. Published physical references (FreeSolv GAFF, ESOL historical model) are presented as context, not used in feature computation, training or selection.

Graph neural models are a future extension; no GNN result is claimed. Descriptor and fingerprint based models are appropriate small-data baselines.

## Calibration and selective prediction

For target y and fitted predictor f(x), define r=|y-f(x)|. Let s be maximum binary Tanimoto similarity between a query fingerprint and training fingerprints. Define h(s)=1+2(1-s), a fixed heuristic scale, bounded between 1 and 3. The adaptive nonconformity score is a=r/h(s).

For n calibration scores, use the k-th order statistic for k=ceil((n+1)(1-alpha)). If k>n, the conformal interval is theoretically unbounded; the training pipeline refuses to deploy that configuration rather than silently clipping it.

- Global: calibrate r and use f±q.
- Adaptive: calibrate a and use f±q h(s).
- Scaffold maximum: for each calibration scaffold g compute max_{i in g} a_i, calibrate the group-max score, and use f±q_group h(s). This targets simultaneous coverage of all members of a group rather than molecular marginals, **if** groups and their within-group sampling are exchangeable.

Classical exact finite-sample conformal coverage needs exchangeability of calibration and future examples. A deliberately disjoint scaffold split plus size-based assignment does not establish that assumption. All reported values are empirical diagnostics. Neither similarity nor group-aware calibration solves arbitrary covariate shift. This project does not promise conditional coverage.

The abstention score is nearest-training similarity. The 20th percentile of *validation* similarity is set as a threshold without test targets. Test molecules below threshold are labeled "abstain", but estimates remain visible to facilitate inspection; consumers must respect the flag. The policy is not a guarantee of error conditional on acceptance.

Three aggregate audit views: molecule-weighted coverage, equal weight per scaffold of within-scaffold coverage, and fraction of scaffold groups whose *every* member is covered. We also report accepted/abstained risk and interval width. Compare calibration methods on unchanged point-model predictions. The selective-risk curve is descriptive and never used to choose the deployed threshold.

## Related work and novelty boundaries

- [Bemis & Murcko, molecular frameworks (1996)](https://doi.org/10.1021/jm9602928): scaffold representation.
- [Wu et al., MoleculeNet (2018)](https://doi.org/10.1039/C7SC02664A): molecular ML benchmarks including scaffold split.
- [Lei et al., Distribution-Free Predictive Inference for Regression (2018)](https://arxiv.org/abs/1604.04173): split conformal regression foundations.
- [Conformal prediction to define applicability domain (2016)](https://doi.org/10.1080/1062936X.2016.1172665): chemical applicability domain via conformal methods.
- [Predicting With Confidence: Using Conformal Prediction in Drug Discovery (2020)](https://doi.org/10.1016/j.xphs.2020.09.055): prior use of conformal prediction in drug discovery.
- [Scaffold-shift uncertainty calibration in molecular activity prediction](https://pubmed.ncbi.nlm.nih.gov/42679554/): closely related recent work on adaptive calibration, scaffold-weighted coverage and risk-aware selection. It reports that gains are not uniform.

We found direct prior art for conformal calibration, applicability-domain assessment, and scaffold-aware uncertainty. The originality here is an independently implemented integrated engineering workflow on hydration free energy, including a clearly fixed acyclic grouping and similarity-driven abstention policy, provenance, group-max audit, physical baseline, API and reproducible artifacts. There is no claim of novel statistical theory, new state-of-the-art performance or publication-ready research. A full systematic literature review and independent data validation would be necessary before making research novelty claims.

## Lifecycle

Each run stores source and model SHA-256 hashes, software versions, parameters, split IDs, test predictions and metrics. The deployed joblib bundle captures fitted model, training fingerprint bank, quantiles, threshold, selected dataset and schema version. Outputs live under separate run folders. The raw data and executable model blobs are excluded from source control. A production system should add an immutable model registry, signed artifacts, calibration/shift monitoring, audit logging, auth, rate limits, a secure deployment pipeline and data retention controls.
