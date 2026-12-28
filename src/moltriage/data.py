"""Dataset ingestion and deterministic chemically grouped partitioning."""
import hashlib
from pathlib import Path
import numpy as np
import pandas as pd
from .chem import featurize

FREESOLV_URL = "https://raw.githubusercontent.com/MobleyLab/FreeSolv/master/database.txt"
ESOL_URL = "https://raw.githubusercontent.com/deepchem/deepchem/master/datasets/delaney-processed.csv"

def sha256(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()

def load(path, dataset):
    rows = []
    if dataset == "freesolv":
        for line in Path(path).read_text().splitlines():
            if line.startswith("#") or not line.strip():
                continue
            a = line.split(";")
            rows.append((a[0].strip(), a[1].strip(), float(a[3]), float(a[5])))
    elif dataset == "esol":
        d = pd.read_csv(path)
        for _, row in d.iterrows():
            rows.append((row["Compound ID"], row["smiles"],
                         row["measured log solubility in mols per litre"],
                         row["ESOL predicted log solubility in mols per litre"]))
    else:
        raise ValueError("Unknown dataset")
    seen, records, descriptors, fps = set(), [], [], []
    invalid = duplicate = 0
    for ident, smile, target, reference in rows:
        try:
            c, scaffold, desc, fp = featurize(smile)
        except ValueError:
            invalid += 1
            continue
        if c in seen:
            duplicate += 1
            continue
        if not np.isfinite(target) or not np.isfinite(reference):
            invalid += 1
            continue
        seen.add(c)
        records.append({"id": ident, "smiles": c, "scaffold": scaffold,
                        "target": float(target), "reference": float(reference)})
        descriptors.append(desc)
        fps.append(fp)
    if not records:
        raise ValueError("No usable molecules")
    return pd.DataFrame(records), np.stack(descriptors), np.stack(fps), {"input_rows": len(rows), "invalid": invalid, "duplicates": duplicate}

def grouped_split(groups, seed=42, fractions=(.55,.15,.15,.15)):
    groups = np.asarray(groups)
    names = ("train", "validation", "calibration", "test")
    frac = np.asarray(fractions)
    if len(frac) != len(names) or np.any(frac <= 0) or not np.isclose(frac.sum(),1):
        raise ValueError("Fractions must be positive and sum to one")
    unique, count = np.unique(groups, return_counts=True)
    if len(unique)<len(names):
        raise ValueError("Need at least four scaffold groups")
    # Assign largest groups first; randomized ties and ratio-targeted greedy balancing.
    rng = np.random.default_rng(seed)
    order = rng.permutation(len(unique))
    order = order[np.argsort(-count[order],kind="stable")]
    allocation, loads = {}, np.zeros(len(names))
    for idx in order:
        # Select largest relative remaining fraction; no targets consulted.
        j = int(np.argmax((frac * len(groups)-loads)/(frac*len(groups))))
        allocation[unique[idx]] = names[j]
        loads[j] += count[idx]
    result = np.asarray([allocation[g] for g in groups])
    if not all(np.any(result==n) for n in names):
        raise ValueError("Partition empty; choose a dataset with more diverse groups")
    return result
