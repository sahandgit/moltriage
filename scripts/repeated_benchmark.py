"""Fixed repeated scaffold splits; no hyperparameter tuning on test results."""
import argparse
import json
from pathlib import Path
import numpy as np
import pandas as pd
from moltriage.model import train

def main():
    p=argparse.ArgumentParser()
    p.add_argument("--data",required=True)
    p.add_argument("--dataset",choices=["freesolv","esol"],default="freesolv")
    p.add_argument("--output",required=True,type=Path)
    args=p.parse_args()
    seeds=[42,7,19,77,111]
    rows=[]
    for seed in seeds:
        m=train(args.data,args.dataset,args.output/f"seed{seed}",seed)
        row={"seed":seed,"selected_model":m["selected_model"],"accepted_fraction":m["accepted_fraction"]}
        for model,v in m["test_models"].items():
            row[f"{model}_mae"]=v["mae"]
            row[f"{model}_rmse"]=v["rmse"]
        for method,v in m["test_intervals"].items():
            for key in ("coverage","macro_scaffold_coverage","all_members_scaffold_coverage","mean_width"):
                row[f"{method}_{key}"]=v["all"][key]
            for stratum in ("accepted","abstained"):
                row[f"{method}_{stratum}_mae"]=v[stratum].get("mae")
        rows.append(row)
    df=pd.DataFrame(rows)
    args.output.mkdir(parents=True,exist_ok=True)
    df.to_csv(args.output/"per_seed.csv",index=False)
    summary=df.drop(columns=["seed","selected_model"]).agg(["mean","std"]).T
    summary.to_csv(args.output/"summary.csv")
    print(summary.round(4).to_string())
if __name__=="__main__": main()
