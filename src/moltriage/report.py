"""Generate honest, reproducible visualizations from a held-out run."""
import json
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

def make_report(run):
    run=Path(run)
    data=pd.read_csv(run/"test_predictions.csv")
    metrics=json.loads((run/"metrics.json").read_text())
    fig,axs=plt.subplots(2,2,figsize=(12,9),constrained_layout=True)
    ax=axs[0,0]
    colors=np.where(data.accepted,"#207d86","#e27c36")
    ax.scatter(data.target,data.prediction,c=colors,alpha=.8,s=24)
    v=data[["target","prediction"]].to_numpy()
    lim=(v.min(),v.max());ax.plot(lim,lim,"--",color="#65758b")
    ax.set(xlabel="Observed",ylabel="Predicted",title="Held-out point estimates")
    ax.text(.03,.94,"Teal: accepted  |  Orange: abstained",transform=ax.transAxes,fontsize=9)
    ax=axs[0,1]
    n=list(metrics["test_models"])
    ax.bar(range(len(n)),[metrics["test_models"][k]["rmse"] for k in n],color="#207d86")
    ax.set(xticks=range(len(n)),xticklabels=[k.replace("_","\n") for k in n],ylabel="RMSE",title="Reference and model comparison")
    ax=axs[1,0]
    methods=list(metrics["test_intervals"]); x=np.arange(len(methods));w=.25
    for i,(key,label) in enumerate([("coverage","Molecule"),("macro_scaffold_coverage","Scaffold macro"),("all_members_scaffold_coverage","All members")]):
        ax.bar(x+(i-1)*w,[metrics["test_intervals"][m]["all"][key] for m in methods],w,label=label)
    ax.axhline(1-metrics["alpha"],color="#c44",ls="--",label="Nominal")
    ax.set(xticks=x,xticklabels=methods,ylim=(0,1.05),ylabel="Empirical coverage",title="Coverage under scaffold shift");ax.legend(fontsize=8)
    ax=axs[1,1]
    s=data.sort_values("nearest_similarity",ascending=False)
    e=np.abs(s.prediction-s.target)
    k=np.arange(1,len(s)+1)
    ax.plot(k/len(s),e.cumsum()/k,color="#207d86",lw=2)
    ax.axvline(metrics["accepted_fraction"],color="#c44",ls="--",label="Fixed validation-derived policy")
    ax.set(xlabel="Retained test fraction (highest similarity first)",ylabel="Selective MAE",title="Applicability-domain diagnostic");ax.legend(fontsize=8)
    units="kcal/mol" if metrics["dataset"]=="freesolv" else "log10(mol/L)"
    fig.suptitle(f"MolTriage | {metrics['dataset']} • {units} • seed {metrics['seed']} • unseen scaffold groups",fontweight="bold")
    fig.savefig(run/"evaluation.png",dpi=180)
    plt.close(fig)
