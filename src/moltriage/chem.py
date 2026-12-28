"""RDKit feature generation; no target information enters chemical features."""
import numpy as np
from rdkit import Chem
from rdkit.Chem import Descriptors, rdFingerprintGenerator
from rdkit.Chem.Scaffolds import MurckoScaffold

FP_SIZE = 512
GEN = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=FP_SIZE)
DESC_NAMES = ("mol_wt", "log_p", "tpsa", "hbd", "hba", "rot_bonds", "rings", "fraction_csp3")
DESC = (Descriptors.MolWt, Descriptors.MolLogP, Descriptors.TPSA,
        Descriptors.NumHDonors, Descriptors.NumHAcceptors,
        Descriptors.NumRotatableBonds, Descriptors.RingCount, Descriptors.FractionCSP3)

def molecule(smiles: str):
    if not isinstance(smiles, str) or not smiles.strip() or len(smiles) > 2048:
        raise ValueError("SMILES must contain 1–2048 characters")
    mol = Chem.MolFromSmiles(smiles)
    if mol is None or not mol.GetNumAtoms():
        raise ValueError("Invalid SMILES")
    if len(Chem.GetMolFrags(mol)) != 1:
        raise ValueError("Only single-component molecules are supported")
    if sum(abs(a.GetFormalCharge()) for a in mol.GetAtoms()) != 0:
        raise ValueError("Only uncharged molecular structures are supported")
    return mol

def scaffold_key(mol) -> str:
    """Cyclic: atom-typed Bemis–Murcko core; acyclic: generic full topology."""
    scaffold = MurckoScaffold.GetScaffoldForMol(mol)
    if scaffold.GetNumAtoms():
        return "ring:" + Chem.MolToSmiles(scaffold, isomericSmiles=False)
    generic = MurckoScaffold.MakeScaffoldGeneric(mol)
    return "acyclic:" + Chem.MolToSmiles(generic, isomericSmiles=False)

def featurize(smiles: str):
    mol = molecule(smiles)
    canonical = Chem.MolToSmiles(mol)
    desc = np.asarray([f(mol) for f in DESC], dtype=np.float64)
    fp = GEN.GetFingerprintAsNumPy(mol).astype(np.uint8)
    if not np.all(np.isfinite(desc)):
        raise ValueError("Nonfinite descriptors")
    return canonical, scaffold_key(mol), desc, fp

def nearest_similarity(query: np.ndarray, bank: np.ndarray, batch_size: int = 128):
    """Maximum binary Tanimoto against an exclusively training fingerprint bank."""
    query, bank = np.asarray(query), np.asarray(bank)
    if query.ndim != 2 or bank.ndim != 2 or query.shape[1] != bank.shape[1] or not len(bank):
        raise ValueError("Fingerprint matrices must have the same width and a nonempty bank")
    if np.any((query != 0) & (query != 1)) or np.any((bank != 0) & (bank != 1)):
        raise ValueError("Expected binary fingerprints")
    bank = bank.astype(np.float32)
    bsum = bank.sum(axis=1)
    out = []
    for start in range(0, len(query), batch_size):
        x = query[start:start + batch_size].astype(np.float32)
        inter = x @ bank.T
        union = x.sum(axis=1)[:, None] + bsum[None, :] - inter
        sim = np.divide(inter, union, out=np.zeros_like(inter), where=union != 0)
        out.append(sim.max(axis=1))
    return np.concatenate(out) if out else np.empty(0)
