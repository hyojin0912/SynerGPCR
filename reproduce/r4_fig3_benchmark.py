"""r4 - Fig. 3 held-out benchmark metrics from the DEPLOYED models' prediction files.

Deployed models (denovo annotation values equal the benchmark file values for 100% of pairs):
  L2: results/L2_v2_clinical/predictions_test.csv          (n = 395, all Final_Label in {1, 2})
  L3: results/L3_v1_clinical_egnn/predictions_test.csv     (105 rows; Final_Label in {1, 2} -> n = 83)
Metrics (Final_Label 1 = antagonist, 2 = agonist, 0 = no agonist/antagonist clinical MoA):
  direction BACC     = mean recall of classes 1 and 2 for argmax(ago_prob, ant_prob) (ties -> agonist);
                       the binding head / non-binder call is ignored (what Fig. 3 reports)
  direction accuracy = fraction of rows with argmax direction == Final_Label
  3-class accuracy   = fraction of rows with Final_Pred == Final_Label (Final_Pred 0 = non-binder call)
  called binder      = rows with Final_Pred != 0 (equals predicted_moa != 'non-binder')
  accuracy-coverage  = the same metrics among rows with confidence_raw >= t, t = 0.00 ... 0.99 (step 0.01),
                       coverage = rows kept / n.
Published values to check: BACC L2 0.882 (n = 395), L3 0.833 (n = 83).  All 12
predictions_test.csv files under results/ are scored so the file that yields a published value can be named.
Cross-check: analysis_v2/performance_summary.csv `activity_bacc` of the test split where available.

Inputs (md5 in r4_inputs.csv): the 12 predictions_test.csv files, L2_v2_clinical/analysis_v2/
  performance_summary.csv, L2_v2_clinical/ablation/withoutInactives/analysis_v2/performance_summary.csv.
Outputs ($SYNERGPCR_OUT): r4_benchmark_metrics.csv, r4_accuracy_coverage.csv,
  r4_published_check.csv, r4_inputs.csv.

Run: python reproduce/r4_fig3_benchmark.py
"""
import glob
import os
import sys

import numpy as np
import pandas as pd

import common as C

PUBLISHED = {"L2": (0.882, 395), "L3": (0.833, 83)}
DEPLOYED = {"L2": "L2_v2_clinical/predictions_test.csv", "L3": "L3_v1_clinical_egnn/predictions_test.csv"}
PERF_SUMMARY = {"L2_v2_clinical/predictions_test.csv": "L2_v2_clinical/analysis_v2/performance_summary.csv",
                "L2_v2_clinical/ablation/withoutInactives/predictions_test.csv":
                    "L2_v2_clinical/ablation/withoutInactives/analysis_v2/performance_summary.csv"}
THRESHOLDS = [round(x, 2) for x in np.arange(0.0, 0.995, 0.01)]


def layer_of(rel):
    """Layer (L2/L3) of a results-relative path."""
    return "L3" if rel.startswith("L3") else "L2"


def load_pred(path):
    """Prediction file restricted to agonist/antagonist labels (Final_Label in {1, 2}), with direction."""
    df = pd.read_csv(path)
    n_all = len(df)
    need = {"Final_Label", "Final_Pred", "ago_prob", "ant_prob", "confidence_raw"}
    if not need <= set(df.columns):
        return None, n_all
    df = df[df.Final_Label.isin([1, 2])].copy()
    df["dir"] = np.where(df.ago_prob >= df.ant_prob, 2, 1)
    return df, n_all


def bacc12(y, p):
    """Mean recall over classes 1 and 2 (nan if a class is absent)."""
    rec = [(p[y == c] == c).mean() for c in (1, 2) if (y == c).any()]
    return float(np.mean(rec)) if len(rec) == 2 else float("nan")


def metrics(df):
    """Direction BACC, direction accuracy, 3-class accuracy, number called binder for a frame."""
    if len(df) == 0:
        return dict(n=0, dir_bacc=np.nan, dir_acc=np.nan, cls3_acc=np.nan, n_called_binder=0)
    y = df.Final_Label.to_numpy()
    return dict(n=len(df), dir_bacc=bacc12(y, df["dir"].to_numpy()),
                dir_acc=float((df["dir"] == df.Final_Label).mean()),
                cls3_acc=float((df.Final_Pred == df.Final_Label).mean()),
                n_called_binder=int((df.Final_Pred != 0).sum()))


def curve(df, tag):
    """Accuracy-coverage table of one model/file."""
    rows = []
    for t in THRESHOLDS:
        s = df[df.confidence_raw >= t - 1e-12]
        m = metrics(s)
        n_ok, n = int((s["dir"] == s.Final_Label).sum()), len(s)
        lo, hi = C.wilson(n_ok, n)
        n3 = int((s.Final_Pred == s.Final_Label).sum())
        lo3, hi3 = C.wilson(n3, n)
        rows.append(dict(model=tag, threshold=t, n_kept=n, coverage=n / len(df), dir_bacc=m["dir_bacc"],
                         dir_acc=m["dir_acc"], dir_acc_lo=lo, dir_acc_hi=hi, cls3_acc=m["cls3_acc"],
                         cls3_lo=lo3, cls3_hi=hi3, n_called_binder=m["n_called_binder"]))
    return rows


def perf_summary_bacc(rel):
    """activity_bacc of the test split from the authors' performance_summary.csv (nan if absent)."""
    if rel not in PERF_SUMMARY:
        return np.nan
    ps = pd.read_csv(C.RESULTS + PERF_SUMMARY[rel])
    return float(ps.loc[ps.split == "test", "activity_bacc"].iloc[0])


def compute():
    """Metrics and accuracy-coverage tables from the prediction files (main and tests)."""
    paths = sorted(glob.glob(C.RESULTS + "**/predictions_test.csv", recursive=True))
    rows, cur = [], []
    for p in paths:
        rel = os.path.relpath(p, C.RESULTS)
        lay = layer_of(rel)
        df, n_all = load_pred(p)
        if df is None:
            continue
        m = metrics(df)
        pub_val, pub_n = PUBLISHED[lay]
        rows.append(dict(file=rel, layer=lay, deployed_model=(rel == DEPLOYED[lay]), md5=C.md5(p), rows_in_file=n_all,
                         n_label12=m["n"], dir_bacc=m["dir_bacc"], dir_bacc_3dp=round(m["dir_bacc"], 3),
                         dir_acc=m["dir_acc"], cls3_acc=m["cls3_acc"], n_called_binder=m["n_called_binder"],
                         performance_summary_activity_bacc=perf_summary_bacc(rel), published=pub_val,
                         rounds_to_published_3dp=bool(round(m["dir_bacc"], 3) == pub_val),
                         n_matches_published=bool(m["n"] == pub_n)))
        if rel == DEPLOYED[lay]:
            cur += curve(df, rel.split("/")[0])
    return dict(r4_benchmark_metrics=pd.DataFrame(rows), r4_accuracy_coverage=pd.DataFrame(cur))


def main():
    """Score every file, write tables and the published-value check."""
    C.banner("r4: held-out benchmark metrics")
    paths = sorted(glob.glob(C.RESULTS + "**/predictions_test.csv", recursive=True))
    summ_paths = [C.RESULTS + p for p in PERF_SUMMARY.values()]
    inputs = C.check_inputs(paths + summ_paths)
    rows, cur = [], []
    for p in paths:
        rel = os.path.relpath(p, C.RESULTS)
        lay = layer_of(rel)
        df, n_all = load_pred(p)
        if df is None:
            print("skipped (missing columns):", rel)
            continue
        m = metrics(df)
        deployed = rel == DEPLOYED[lay]
        pub_val, pub_n = PUBLISHED[lay]
        rows.append(dict(file=rel, layer=lay, deployed_model=deployed, md5=C.md5(p), rows_in_file=n_all,
                         n_label12=m["n"], dir_bacc=m["dir_bacc"], dir_bacc_3dp=round(m["dir_bacc"], 3),
                         dir_acc=m["dir_acc"], cls3_acc=m["cls3_acc"], n_called_binder=m["n_called_binder"],
                         performance_summary_activity_bacc=perf_summary_bacc(rel),
                         published=pub_val, rounds_to_published_3dp=bool(round(m["dir_bacc"], 3) == pub_val),
                         n_matches_published=bool(m["n"] == pub_n)))
        if deployed:
            cur += curve(df, rel.split("/")[0])
    out = pd.DataFrame(rows)
    sel = out[out.layer.isin(["L2", "L3"])]
    print(sel[["file", "deployed_model", "n_label12", "dir_bacc", "dir_acc", "cls3_acc", "n_called_binder",
               "rounds_to_published_3dp"]].round(4).to_string(index=False))
    chk = []
    for lay, (pub_val, pub_n) in PUBLISHED.items():
        dep = out[(out.layer == lay) & out.deployed_model].iloc[0]
        hits = out[(out.layer == lay) & out.rounds_to_published_3dp & out.n_matches_published]
        chk.append(dict(layer=lay, published_bacc=pub_val, published_n=pub_n, deployed_file=dep.file,
                        deployed_bacc=dep.dir_bacc, deployed_bacc_3dp=dep.dir_bacc_3dp,
                        deployed_n=dep.n_label12, deployed_reproduces_published=bool(dep.rounds_to_published_3dp),
                        files_rounding_to_published_3dp="; ".join(hits.file) if len(hits) else "none",
                        n_called_binder_deployed=dep.n_called_binder))
    check = pd.DataFrame(chk)
    print(check.T.to_string())
    C.save_csv(inputs, "r4_inputs.csv")
    C.save_csv(out, "r4_benchmark_metrics.csv")
    C.save_csv(pd.DataFrame(cur), "r4_accuracy_coverage.csv")
    C.save_csv(check, "r4_published_check.csv")
    return 0


if __name__ == "__main__":
    sys.exit(main())
