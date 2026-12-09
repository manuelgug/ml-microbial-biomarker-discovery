#!/usr/bin/env python3
"""Leakage-aware model training and evaluation for one feature set (k-mer or gene patterns).

Models   : L1 logistic regression, random forest, XGBoost, linear SVM
CV schemes (discovery genomes only):
  random          stratified 5-fold, ignores phylogeny (the leaky baseline)
  clonal_group    stratified group 5-fold; whole clonal groups (ANI >= 99.9 %) stay together
  leave_taxon_out one fold per L. monocytogenes lineage and per non-target species: tests
                  generalisation to an unseen lineage, and false positives on an unseen species
Single-marker test: in every training fold, each model's top-ranked target-associated feature
  (and the classical rule 'max target prevalence - max non-target species prevalence') is used
  alone as a presence/absence test on the held-out genomes, which is what a single PCR target does.
Final models (all discovery genomes) -> feature importance (|coef|, Gini, mean |SHAP| via XGBoost
  TreeSHAP), fold-wise selection stability, and prediction of the untouched external set.
"""
import argparse, os, sys, warnings
import numpy as np, pandas as pd
from sklearn.linear_model import LogisticRegression
from sklearn.ensemble import RandomForestClassifier
from sklearn.svm import LinearSVC
from sklearn.model_selection import StratifiedKFold, StratifiedGroupKFold, LeaveOneGroupOut
from sklearn.metrics import roc_auc_score, average_precision_score
import xgboost as xgb

warnings.filterwarnings("ignore")


def make_models(seed, threads, pos_weight):
    return {
        "l1_logreg": lambda: LogisticRegression(penalty="l1", solver="liblinear", C=0.1,
                                                class_weight="balanced", max_iter=2000, random_state=seed),
        "random_forest": lambda: RandomForestClassifier(n_estimators=500, max_features="sqrt",
                                                        class_weight="balanced", n_jobs=threads,
                                                        random_state=seed),
        "xgboost": lambda: xgb.XGBClassifier(n_estimators=300, max_depth=3, learning_rate=0.1, subsample=0.8,
                                             colsample_bytree=0.5, tree_method="hist", n_jobs=threads,
                                             scale_pos_weight=pos_weight, random_state=seed, verbosity=0),
        "linear_svm": lambda: LinearSVC(C=0.01, class_weight="balanced", max_iter=20000, random_state=seed),
    }


def score(m, X):
    return m.predict_proba(X)[:, 1] if hasattr(m, "predict_proba") else m.decision_function(X)


def threshold(name):
    return 0.0 if name == "linear_svm" else 0.5


def importance(name, m, X=None):
    if name in ("l1_logreg", "linear_svm"):
        return m.coef_.ravel()
    if name == "random_forest":
        return m.feature_importances_
    contrib = m.get_booster().predict(xgb.DMatrix(X), pred_contribs=True)[:, :-1]   # TreeSHAP
    return np.abs(contrib).mean(0)


def ranked_positive(imp, name, pos_mask):
    """Rank features by importance, keeping only target-associated ones (usable as PCR targets).
    For linear models the coefficient sign must point to the target class as well."""
    ok = pos_mask & ((imp > 0) if name in ("l1_logreg", "linear_svm") else (imp > 0))
    order = np.argsort(-np.abs(imp))
    return order[ok[order]]


def rule_rank(X, y, groups):
    """Classical comparative-genomics ranking: target prevalence minus the worst non-target taxon."""
    tp = X[y == 1].mean(0)
    worst = np.zeros(X.shape[1])
    for g in np.unique(groups[y == 0]):
        worst = np.maximum(worst, X[(y == 0) & (groups == g)].mean(0))
    s = tp - worst
    order = np.argsort(-s, kind="stable")
    return order[(tp > worst)[order]]


def metrics(y, s, thr):
    pred = s >= thr
    out = dict(n=len(y), n_target=int(y.sum()),
               sensitivity=(pred & (y == 1)).sum() / max((y == 1).sum(), 1),
               specificity=(~pred & (y == 0)).sum() / max((y == 0).sum(), 1),
               false_pos=int((pred & (y == 0)).sum()), false_neg=int((~pred & (y == 1)).sum()))
    if 0 < y.sum() < len(y):
        out.update(roc_auc=roc_auc_score(y, s), pr_auc=average_precision_score(y, s))
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--features", required=True); ap.add_argument("--patterns", required=True)
    ap.add_argument("--genomes", required=True); ap.add_argument("--kind", required=True)
    ap.add_argument("--folds", type=int, default=5); ap.add_argument("--top_k", type=int, default=20)
    ap.add_argument("--threads", type=int, default=4); ap.add_argument("--seed", type=int, default=42)
    a = ap.parse_args()

    F = np.load(a.features, allow_pickle=True)
    meta = pd.read_csv(a.genomes, sep="\t").set_index("accession").loc[F["genomes"]].reset_index()
    pats = F["patterns"]; Xall = F["X"].astype(np.float32)
    stats = pd.read_csv(a.patterns, sep="\t")
    disc = (meta.set == "discovery").values
    X, y = Xall[disc], meta.y.values[disc]
    Xe, ye = Xall[~disc], meta.y.values[~disc]
    md = meta[disc].reset_index(drop=True)
    pos_weight = (y == 0).sum() / max(y.sum(), 1)
    models = make_models(a.seed, a.threads, pos_weight)
    print(f"{a.kind}: {X.shape[0]} discovery genomes x {X.shape[1]:,} patterns; external {len(ye)}", file=sys.stderr)

    schemes = {
        "random": StratifiedKFold(a.folds, shuffle=True, random_state=a.seed).split(X, y),
        "clonal_group": StratifiedGroupKFold(a.folds, shuffle=True, random_state=a.seed).split(X, y, md.clonal_group),
        "leave_taxon_out": LeaveOneGroupOut().split(X, y, md.taxon_group),
    }
    preds, single, stab = [], [], []
    for scheme, splits in schemes.items():
        for fold, (tr, te) in enumerate(splits):
            Xtr, ytr = X[tr], y[tr]
            pos_mask = Xtr[ytr == 1].mean(0) > Xtr[ytr == 0].mean(0)
            rankings = {"rule_based": rule_rank(Xtr, ytr, md.taxon_group.values[tr])}
            for name, mk in models.items():
                m = mk().fit(Xtr, ytr)
                s = score(m, X[te])
                preds.append(pd.DataFrame(dict(kind=a.kind, scheme=scheme, fold=fold, model=name,
                                               accession=md.accession.values[te], y=y[te], score=s,
                                               pred=(s >= threshold(name)).astype(int),
                                               held_out=md.taxon_group.values[te])))
                rk = ranked_positive(importance(name, m, Xtr), name, pos_mask)
                rankings[name] = rk
                if scheme == "clonal_group":
                    stab += [dict(kind=a.kind, model=name, fold=fold, pattern=pats[i], rank=r + 1)
                             for r, i in enumerate(rk[:a.top_k])]
            for name, rk in rankings.items():          # single-marker presence test
                if not len(rk):
                    continue
                f = rk[0]
                single.append(pd.DataFrame(dict(kind=a.kind, scheme=scheme, fold=fold, ranking=name,
                                                pattern=pats[f], accession=md.accession.values[te],
                                                y=y[te], pred=X[te, f].astype(int),
                                                held_out=md.taxon_group.values[te])))
            print(f"  {scheme} fold {fold} done", file=sys.stderr)
    P = pd.concat(preds); S = pd.concat(single)
    P.to_csv(f"{a.kind}_cv_predictions.tsv.gz", sep="\t", index=False)
    S.to_csv(f"{a.kind}_single_marker.tsv.gz", sep="\t", index=False)

    rows = []
    for (scheme, name), d in P.groupby(["scheme", "model"]):
        r = dict(kind=a.kind, scheme=scheme, model=name, **metrics(d.y.values, d.score.values, threshold(name)))
        nn = d[(d.y == 0) & d.held_out.str.startswith("L_")]
        r["fp_listeria_nontarget"] = int(nn.pred.sum())
        rows.append(r)
    pd.DataFrame(rows).round(4).to_csv(f"{a.kind}_cv_metrics.tsv", sep="\t", index=False)

    # final models on all discovery genomes: importance + external validation
    imp_rows, ext_rows = [], []
    pos_mask = X[y == 1].mean(0) > X[y == 0].mean(0)
    for name, mk in models.items():
        m = mk().fit(X, y)
        imp = importance(name, m, X)
        rk = ranked_positive(imp, name, pos_mask)
        rank = np.full(len(pats), np.nan); rank[rk] = np.arange(1, len(rk) + 1)
        imp_rows.append(pd.DataFrame(dict(kind=a.kind, model=name, pattern=pats, importance=imp, rank_pos=rank)))
        if name == "xgboost":
            contrib = m.get_booster().predict(xgb.DMatrix(X), pred_contribs=True)[:, :-1]
            top = np.argsort(-np.abs(contrib).mean(0))[:15]
            np.savez_compressed(f"{a.kind}_xgb_shap.npz", shap=contrib[:, top], X=X[:, top], patterns=pats[top],
                                taxon=md.taxon_group.values, label=md.label.values)
        s = score(m, Xe)
        e = metrics(ye, s, threshold(name))
        ext_rows.append(dict(kind=a.kind, model=name, **e))
        for g, d in meta[~disc].assign(pred=(s >= threshold(name))).groupby("taxon_group"):
            ext_rows.append(dict(kind=a.kind, model=name, held_out=g, n=len(d), n_positive=int(d.pred.sum())))
    pd.concat(imp_rows).to_csv(f"{a.kind}_importance.tsv.gz", sep="\t", index=False)
    pd.DataFrame(ext_rows).round(4).to_csv(f"{a.kind}_external_metrics.tsv", sep="\t", index=False)
    st = pd.DataFrame(stab)
    if len(st):
        st = st.groupby(["kind", "model", "pattern"]).size().rename("n_folds_top").reset_index()
        st["selection_freq"] = (st.n_folds_top / a.folds).round(3)
    st.to_csv(f"{a.kind}_stability.tsv", sep="\t", index=False)
    print(pd.DataFrame(rows)[["scheme", "model", "roc_auc", "sensitivity", "specificity", "false_pos"]]
          .round(3).to_string(), file=sys.stderr)


if __name__ == "__main__":
    main()
