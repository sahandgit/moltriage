"""Split conformal calibration and selective-risk audit."""
import numpy as np

def quantile(scores, alpha):
    scores = np.asarray(scores, dtype=float)
    if scores.ndim != 1 or not len(scores) or not np.all(np.isfinite(scores)) or np.any(scores<0):
        raise ValueError("Scores must be nonempty finite nonnegative vector")
    if not 0<alpha<1:
        raise ValueError("alpha must lie strictly between 0 and 1")
    rank = int(np.ceil((len(scores)+1)*(1-alpha)))
    if rank > len(scores):
        return float("inf")
    return float(np.partition(scores,rank-1)[rank-1])

def scale(similarity, strength=2.0):
    sim = np.asarray(similarity, dtype=float)
    if np.any(~np.isfinite(sim)) or np.any((sim<0)|(sim>1)) or strength<0:
        raise ValueError("Invalid similarity or strength")
    return 1 + strength*(1-sim)

def calibrate(y, pred, sim, groups, alpha=.1, strength=2.):
    y, pred, sim, groups = map(np.asarray,(y,pred,sim,groups))
    if any(a.shape!=y.shape for a in (pred,sim,groups)) or y.ndim!=1:
        raise ValueError("Aligned 1D arrays required")
    residual = np.abs(y-pred)
    normalized = residual/scale(sim,strength)
    group_max = np.asarray([normalized[groups==g].max() for g in np.unique(groups)])
    return {"global":quantile(residual,alpha),"adaptive":quantile(normalized,alpha),
            "group_max":quantile(group_max,alpha)}

def intervals(pred, sim, q, strength=2.):
    pred = np.asarray(pred)
    return {name: (pred-half, pred+half) for name, half in
            {"global":np.full_like(pred,q["global"],dtype=float),
             "adaptive":q["adaptive"]*scale(sim,strength),
             "group_max":q["group_max"]*scale(sim,strength)}.items()}

def evaluate(y, pred, groups, lower, upper, mask=None):
    y,pred,groups,lower,upper = map(np.asarray,(y,pred,groups,lower,upper))
    if mask is None:
        mask=np.ones(len(y),bool)
    y,pred,groups,lower,upper = (a[mask] for a in (y,pred,groups,lower,upper))
    if len(y)==0:
        return {"n":0}
    cover=(y>=lower)&(y<=upper)
    err=np.abs(y-pred)
    group_cover=[cover[groups==g] for g in np.unique(groups)]
    width=float(np.mean(upper-lower))
    return {"n":len(y),"groups":len(group_cover),"mae":float(err.mean()),
            "rmse":float(np.sqrt(np.mean(err**2))),"coverage":float(cover.mean()),
            "macro_scaffold_coverage":float(np.mean([c.mean() for c in group_cover])),
            "all_members_scaffold_coverage":float(np.mean([c.all() for c in group_cover])),
            "mean_width": width if np.isfinite(width) else None}
