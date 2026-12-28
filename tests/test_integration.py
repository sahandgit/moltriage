from pathlib import Path
import joblib
import numpy as np
import pandas as pd
from fastapi.testclient import TestClient
from moltriage.model import train,predict
from moltriage.api import create_app

def test_end_to_end(tmp_path):
    # Synthetic demo targets only, generated for test coverage, not a scientific benchmark.
    # Multiple distinct acyclic topology scaffold groups; no external data needed in CI.
    smiles=["C"*n+"O" for n in range(1,41)]
    table=pd.DataFrame({"Compound ID":[str(i) for i in range(40)],
       "smiles":smiles,"measured log solubility in mols per litre":np.linspace(1,-5,40),
       "ESOL predicted log solubility in mols per litre":np.linspace(1,-4,40)})
    path=tmp_path/"fixture.csv"; table.to_csv(path,index=False)
    out=tmp_path/"run"
    report=train(path,"esol",out,seed=42,alpha=.3)
    bundle=joblib.load(out/"bundle.joblib")
    result=predict(bundle,"CCO")
    assert result["status"] in ("accepted","abstain")
    assert result["intervals"]["adaptive"][0]<=result["prediction"]<=result["intervals"]["adaptive"][1]
    split=pd.read_csv(out/"split_manifest.csv")
    assert split.groupby("scaffold").split.nunique().max()==1
    assert len(report["bundle_sha256"])==64
    assert sum(s["molecules"] for s in report["splits"].values())==40
    with TestClient(create_app(out/"bundle.joblib")) as client:
        assert client.get("/health").status_code==200
        response=client.post("/predict",json={"smiles":"CCO"})
        assert response.status_code==200
        assert response.json()["prediction"]==result["prediction"]
        assert client.post("/predict",json={"smiles":"nonsense"}).status_code==422
