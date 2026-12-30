#!/usr/bin/env python3
"""Two additional summaries, computed from the outputs of the notebook and of rerun_all.sh.

1. Present features only (_work/tables/tableS6b_present_features.csv and
   _work/tables/tableS6c_new_terms.csv)
   Number of terms, total and mean information content (IC) per individual, once with
   all features and once with present (observed) features only, and how many terms of
   each individual needed the post-workshop vocabulary, split into present and absent
   (excluded) features. Same statistics as Supplementary Table S6: paired Wilcoxon
   signed-rank test, Holm correction across cohorts, bootstrap 95% CI of the mean
   paired difference (10,000 resamples, seed 20260813).

2. Identical LIRICAL scores (_work/tables/tableS4e_rank_ties.csv)
   Several diseases can reach the same post-test probability. Their order, and with it
   the rank of the causal disease, then depends on the order of the diseases in the
   annotation file. For every comparison the table gives top-1 recall, top-10 recall
   and the median rank as reported, in the best case (causal disease first among the
   tied diseases) and in the worst case (last among them).

Inputs (all written by the notebook and by rerun_all.sh):
    _work/intermediate/semantic_term_level.csv
    _work/lirical/<cohort>/old/*.json and _work/lirical/<cohort>/new/*.json
    _work/lirical/<cohort>.<condition>.csv

Run from src/analysis after "Restart and Run All" of the notebook:
    python sensitivity_checks.py
"""
from __future__ import annotations

import glob
import json
import os

import numpy as np
import pandas as pd
from scipy import stats

HERE = os.path.dirname(os.path.abspath(__file__))
WORK = os.path.join(HERE, "_work")
COHORT_ORDER = ["SOCS1", "APDS1", "NFKB1"]


# ------------------------------------------------------------------ statistics
def boot_ci_mean(d, n_boot=10000, seed=20260813, level=0.95):
    """Bootstrap percentile CI of the mean paired difference (as in figures/fig3_panels.py)."""
    d = np.asarray(d, float)
    if d.size == 0:
        return np.nan, np.nan
    rng = np.random.default_rng(seed)
    idx = rng.integers(0, d.size, size=(n_boot, d.size))
    means = d[idx].mean(axis=1)
    a = (1.0 - level) / 2.0
    return float(np.quantile(means, a)), float(np.quantile(means, 1.0 - a))


def holm(p):
    p = np.asarray(p, float)
    adj = np.empty(p.size)
    run = 0.0
    for k, i in enumerate(np.argsort(p)):
        run = max(run, (p.size - k) * p[i])
        adj[i] = min(run, 1.0)
    return adj


def cohorts():
    found = [c for c in COHORT_ORDER if os.path.isdir(os.path.join(WORK, "lirical", c, "new"))]
    if not found:
        raise SystemExit("No staged phenopackets under _work/lirical/<cohort>/new. Run the notebook first.")
    return found


# ------------------------------------------------------------------ part 1
def features(path):
    """{term id: True if recorded as absent} for one phenopacket."""
    with open(path, encoding="utf-8") as fh:
        pp = json.load(fh)
    return {f["type"]["id"]: bool(f.get("excluded")) for f in pp.get("phenotypicFeatures", [])}


def per_individual():
    terms = pd.read_csv(os.path.join(WORK, "intermediate", "semantic_term_level.csv"))
    ic = {(r.phenopacket, r.version, r.curie): r.ic for r in terms.itertuples()}
    rows = []
    for cohort in cohorts():
        for new_path in sorted(glob.glob(os.path.join(WORK, "lirical", cohort, "new", "*.json"))):
            name = os.path.basename(new_path)
            old_path = os.path.join(WORK, "lirical", cohort, "old", name)
            if not os.path.exists(old_path):
                continue
            post, pre = features(new_path), features(old_path)
            row = dict(cohort=cohort, phenopacket=name)
            for scope, keep in (("all", lambda absent: True), ("present", lambda absent: not absent)):
                t_post = [t for t, absent in post.items() if keep(absent)]
                t_pre = [t for t, absent in pre.items() if keep(absent)]
                ic_post = [ic[(name, "new", t)] for t in t_post if (name, "new", t) in ic]
                ic_pre = [ic[(name, "old", t)] for t in t_pre if (name, "old", t) in ic]
                row[f"terms_post_{scope}"] = len(t_post)
                row[f"terms_pre_{scope}"] = len(t_pre)
                row[f"total_ic_post_{scope}"] = float(sum(ic_post))
                row[f"total_ic_pre_{scope}"] = float(sum(ic_pre))
                row[f"mean_ic_post_{scope}"] = float(np.mean(ic_post)) if ic_post else np.nan
                row[f"mean_ic_pre_{scope}"] = float(np.mean(ic_pre)) if ic_pre else np.nan
            # a term of the post-workshop profile that is missing from the pre-workshop
            # profile did not exist in the earlier release
            row["new_terms_present"] = sum(1 for t, absent in post.items() if not absent and t not in pre)
            row["new_terms_absent"] = sum(1 for t, absent in post.items() if absent and t not in pre)
            rows.append(row)
    return pd.DataFrame(rows)


def paired_summary(df):
    out = []
    for scope in ("all", "present"):
        for metric in ("terms", "total_ic", "mean_ic"):
            block = []
            for cohort in cohorts():
                s = df[df.cohort == cohort].dropna(subset=[f"{metric}_pre_{scope}", f"{metric}_post_{scope}"])
                pre = s[f"{metric}_pre_{scope}"].to_numpy(float)
                post = s[f"{metric}_post_{scope}"].to_numpy(float)
                d = post - pre
                n_inf = int((d != 0).sum())
                p = stats.wilcoxon(post, pre, alternative="two-sided").pvalue if n_inf else np.nan
                lo, hi = boot_ci_mean(d)
                block.append(dict(
                    features=scope, metric=metric, cohort=cohort, n=len(s), n_informative=n_inf,
                    pre_mean=pre.mean() if len(s) else np.nan, post_mean=post.mean() if len(s) else np.nan,
                    delta_mean=d.mean() if len(s) else np.nan, delta_lo=lo, delta_hi=hi,
                    gain_pct=(post.mean() - pre.mean()) / pre.mean() * 100 if len(s) and pre.mean() else np.nan,
                    n_improved=int((d > 0).sum()), n_worse=int((d < 0).sum()), p_raw=p))
            res = pd.DataFrame(block)
            res["p_holm"] = np.nan
            m = res.p_raw.notna()
            if m.any():
                res.loc[m, "p_holm"] = holm(res.loc[m, "p_raw"].to_numpy())
            out.append(res)
    return pd.concat(out, ignore_index=True)


def new_term_summary(df):
    rows = []
    for cohort, s in [(c, df[df.cohort == c]) for c in cohorts()] + [("all cohorts", df)]:
        both = s.new_terms_present + s.new_terms_absent
        rows.append(dict(
            cohort=cohort, n=len(s),
            individuals_with_new_term=int((both > 0).sum()),
            individuals_with_new_present_term=int((s.new_terms_present > 0).sum()),
            individuals_with_new_absent_term=int((s.new_terms_absent > 0).sum()),
            new_terms_total=int(both.sum()),
            new_present_terms_total=int(s.new_terms_present.sum()),
            new_absent_terms_total=int(s.new_terms_absent.sum()),
            new_terms_per_individual=both.mean(),
            new_present_terms_per_individual=s.new_terms_present.mean(),
            new_absent_terms_per_individual=s.new_terms_absent.mean()))
    return pd.DataFrame(rows)


# ------------------------------------------------------------------ part 2
def rank_ties():
    rows = []
    for cohort in cohorts():
        for path in sorted(glob.glob(os.path.join(WORK, "lirical", f"{cohort}.*.csv"))):
            condition = os.path.basename(path)[len(cohort) + 1:-len(".csv")]
            d = pd.read_csv(path)
            if not {"phenopacket", "rank", "is_causal", "post_test_proba"} <= set(d.columns):
                continue
            d["is_causal"] = d["is_causal"].astype(str).str.lower() == "true"
            reported, best, worst, tied, tied_at_one = [], [], [], 0, 0
            for _, g in d.groupby("phenopacket"):
                c = g[g.is_causal]
                if c.empty:
                    continue
                p = c.post_test_proba.iloc[0]
                b = int((g.post_test_proba > p).sum()) + 1
                w = int((g.post_test_proba >= p).sum())
                reported.append(int(c["rank"].iloc[0])); best.append(b); worst.append(w)
                if w > b:
                    tied += 1
                    tied_at_one += int(p >= 1.0)
            r, b, w = (np.array(x) for x in (reported, best, worst))
            n = len(r)
            if n == 0:
                continue
            rows.append(dict(
                cohort=cohort, condition=condition, n=n,
                n_tied=tied, n_tied_at_probability_1=tied_at_one,
                top1_reported=int((r <= 1).sum()), top1_best=int((b <= 1).sum()), top1_worst=int((w <= 1).sum()),
                top1_reported_pct=(r <= 1).mean() * 100, top1_best_pct=(b <= 1).mean() * 100,
                top1_worst_pct=(w <= 1).mean() * 100,
                top10_reported=int((r <= 10).sum()), top10_best=int((b <= 10).sum()), top10_worst=int((w <= 10).sum()),
                median_reported=float(np.median(r)), median_best=float(np.median(b)), median_worst=float(np.median(w))))
    return pd.DataFrame(rows)


def main():
    tables = os.path.join(WORK, "tables")
    os.makedirs(tables, exist_ok=True)

    df = per_individual()
    s6b = paired_summary(df)
    s6c = new_term_summary(df)
    s6b.to_csv(os.path.join(tables, "tableS6b_present_features.csv"), index=False)
    s6c.to_csv(os.path.join(tables, "tableS6c_new_terms.csv"), index=False)
    df.to_csv(os.path.join(WORK, "intermediate", "present_features_patient_level.csv"), index=False)

    ties = rank_ties()
    ties.to_csv(os.path.join(tables, "tableS4e_rank_ties.csv"), index=False)

    pd.set_option("display.width", 220)
    print("Terms, total IC and mean IC per individual (pre to post)")
    print(s6b.round(4).to_string(index=False))
    print("\nTerms that needed the post-workshop vocabulary")
    print(s6c.round(3).to_string(index=False))
    print("\nIdentical LIRICAL scores: reported, best case and worst case")
    print(ties.round(1).to_string(index=False))
    print("\nWritten: tableS6b_present_features.csv, tableS6c_new_terms.csv, tableS4e_rank_ties.csv in _work/tables")


if __name__ == "__main__":
    main()
