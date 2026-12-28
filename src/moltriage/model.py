"""Train and serve deterministic molecular prediction models."""
from pathlib import Path
import json
import platform
import time
import hashlib
import joblib
import numpy as np
import pandas as pd
import sklearn
import rdkit
from sklearn.linear_model import Ridge
from sklearn.ensemble import RandomForestRegressor
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler
from . import __version__
from .chem import featurize, nearest_similarity
from .data import load, grouped_split, sha256
from .calibration import calibrate, intervals, evaluate

def point_metrics(y,p):
    e=np.asarray(y)-np.asarray(p)
    return {"mae":float(np.mean(np.abs(e))),"rmse":float(np.sqrt(np.mean(e**2)))}

def train(data_path,dataset,out,seed=42,alpha=.1,strength=2.,abstain_quantile=.2):
    start=time.perf_counter()
    if not 0<=abstain_quantile<1:
        raise ValueError("abstain_quantile must lie in [0,1)")
    out=Path(out)
    out.mkdir(parents=True,exist_ok=True)
    df,desc,fp,ingestion=load(data_path,dataset)
    split=grouped_split(df.scaffold,seed)
    df["split"]=split
    y=df.target.to_numpy()
    groups=df.scaffold.to_numpy()
    tr,va,ca,te=(split==n for n in ("train","validation","calibration","test"))
    features={"ridge":desc,"random_forest":np.column_stack((desc,fp))}
    models={"ridge":make_pipeline(StandardScaler(),Ridge(alpha=1.)),
            "random_forest":RandomForestRegressor(n_estimators=160,min_samples_leaf=2,random_state=seed,n_jobs=1)}
    baseline={"training_mean":np.full(len(y),y[tr].mean()),"published_reference":df.reference.to_numpy()}
    pred=dict(baseline)
    for name,m in models.items():
        m.fit(features[name][tr],y[tr])
        pred[name]=m.predict(features[name])
    validation={n:point_metrics(y[va],p[va]) for n,p in pred.items()}
    chosen=min(models,key=lambda n:validation[n]["rmse"])
    p=pred[chosen]
    sim=np.full(len(y),np.nan)
    sim[~tr]=nearest_similarity(fp[~tr],fp[tr])
    threshold=float(np.quantile(sim[va],abstain_quantile))
    q=calibrate(y[ca],p[ca],sim[ca],groups[ca],alpha,strength)
    if not np.isfinite(list(q.values())).all():
        raise ValueError("Insufficient calibration observations/groups for requested alpha")
    pred_int=intervals(p[te],sim[te],q,strength)
    accept=sim[te]>=threshold
    report={"schema_version":1,"dataset":dataset,"source_sha256":sha256(data_path),
            "seed":seed,"alpha":alpha,"strength":strength,"abstain_quantile":abstain_quantile,
            "ingestion":ingestion,
            "splits":{n:{"molecules":int(np.sum(split==n)),"scaffolds":int(df.loc[split==n,"scaffold"].nunique())} for n in np.unique(split)},
            "validation_models":validation,"test_models":{n:point_metrics(y[te],v[te]) for n,v in pred.items()},
            "selected_model":chosen,"similarity_threshold":threshold,"accepted_fraction":float(accept.mean()),
            "calibration_quantiles":q,"test_intervals":{},
            "comparison_note":"Published reference uses externally derived model; not trained on this project split.",
            "versions":{"python":platform.python_version(),"rdkit":rdkit.__version__,"numpy":np.__version__,"sklearn":sklearn.__version__,"moltriage":__version__}}
    for name,(lo,hi) in pred_int.items():
        report["test_intervals"][name]={
            "all":evaluate(y[te],p[te],groups[te],lo,hi),
            "accepted":evaluate(y[te],p[te],groups[te],lo,hi,accept),
            "abstained":evaluate(y[te],p[te],groups[te],lo,hi,~accept)}
    test=df.loc[te].copy()
    test["prediction"]=p[te]
    test["nearest_similarity"]=sim[te]
    test["accepted"]=accept
    for name,(lo,hi) in pred_int.items():
        test[f"{name}_lower"],test[f"{name}_upper"]=lo,hi
    for name in pred:
        test[f"pred_{name}"]=pred[name][te]
    report["duration_seconds"]=round(time.perf_counter()-start,3)
    bundle={"schema_version":1,"model":models[chosen],"model_name":chosen,"fingerprints":fp[tr],
            "threshold":threshold,"quantiles":q,"strength":strength,"dataset":dataset,
            "alpha":alpha,"source_sha256":report["source_sha256"]}
    joblib.dump(bundle,out/"bundle.joblib")
    report["bundle_sha256"]=hashlib.sha256((out/"bundle.joblib").read_bytes()).hexdigest()
    (out/"metrics.json").write_text(json.dumps(report,indent=2,allow_nan=False)+"\n")
    df[["id","scaffold","split"]].to_csv(out/"split_manifest.csv",index=False)
    test.to_csv(out/"test_predictions.csv",index=False)
    return report

def predict(bundle,smiles):
    canonical,scaffold,desc,fp=featurize(smiles)
    x=desc if bundle["model_name"]=="ridge" else np.concatenate((desc,fp))
    pred=float(bundle["model"].predict(x.reshape(1,-1))[0])
    similarity=float(nearest_similarity(fp.reshape(1,-1),bundle["fingerprints"])[0])
    pairs=intervals(np.array([pred]),np.array([similarity]),bundle["quantiles"],bundle["strength"])
    return {"smiles":canonical,"scaffold":scaffold,"target":bundle["dataset"],
            "prediction":pred,"units":"kcal/mol" if bundle["dataset"]=="freesolv" else "log10(mol/L)",
            "nearest_training_similarity":similarity,"status":"accepted" if similarity>=bundle["threshold"] else "abstain",
            "nominal_level":1-bundle["alpha"],"intervals":{n:[float(v[0][0]),float(v[1][0])] for n,v in pairs.items()},
            "warning":"Research estimate only; nominal coverage is not guaranteed under scaffold shift."}
