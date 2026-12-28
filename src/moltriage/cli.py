"""Command-line interface."""
import argparse
import json
import urllib.request
from pathlib import Path
import joblib
from .data import FREESOLV_URL, ESOL_URL
from .model import train,predict

def main():
    p=argparse.ArgumentParser(prog="moltriage")
    sub=p.add_subparsers(dest="command",required=True)
    d=sub.add_parser("download"); d.add_argument("--dataset",choices=["freesolv","esol"],default="freesolv"); d.add_argument("--out",required=True,type=Path)
    t=sub.add_parser("train"); t.add_argument("--data",required=True); t.add_argument("--dataset",choices=["freesolv","esol"],default="freesolv"); t.add_argument("--out",required=True); t.add_argument("--seed",type=int,default=42); t.add_argument("--alpha",type=float,default=.1)
    pr=sub.add_parser("predict"); pr.add_argument("--bundle",required=True); pr.add_argument("smiles")
    r=sub.add_parser("report"); r.add_argument("--run",required=True)
    a=p.parse_args()
    if a.command=="download":
        a.out.parent.mkdir(parents=True,exist_ok=True)
        with urllib.request.urlopen(FREESOLV_URL if a.dataset=="freesolv" else ESOL_URL,timeout=30) as response:
            a.out.write_bytes(response.read())
        print(a.out)
    elif a.command=="train":
        print(json.dumps(train(a.data,a.dataset,a.out,a.seed,a.alpha),indent=2))
    elif a.command=="predict":
        print(json.dumps(predict(joblib.load(a.bundle),a.smiles),indent=2))
    else:
        from .report import make_report
        make_report(a.run)
if __name__=="__main__":
    main()
