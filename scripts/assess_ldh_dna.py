"""Assess the per-array LDH and DNA readouts as regression targets.

Regenerates every number in reference/tggates_ldh_assessment.md. Analysis only:
writes no data file.

  Rscript scripts/dump_tggates_coldata.R <toxicoset.rds> <coldata.csv>
  python  scripts/assess_ldh_dna.py <coldata.csv>

Reads reference/tggates_viability.csv and tggates_compound_covariates.csv.

Two methodological points, both of which change the answer:

1. RESPONDER THRESHOLD. A compound's response is the most extreme of its ~18
   treated arrays, so it is an extreme-order statistic and drifts away from 100
   under pure noise. A fixed "3 x control SD" cut credits that drift as signal.
   The null used here applies the SAME extreme statistic to each compound's own
   CONTROL arrays, centring each on the mean of the remaining controls, and
   takes the 95th percentile of that distribution as the threshold.

2. REPLICATE VARIANCE. Every compound x duration x dose group holds exactly 2
   replicates. Dividing the within-group residual sum of squares by n-1 -- the
   obvious thing, and what the first draft of the assessment did -- understates
   replicate variance by a factor of 2 and inflates the R^2 ceiling (it gave
   0.95 for LDH and 0.77 for DNA against the correct 0.90 and 0.53). The
   divisor must be n - n_groups.
"""
import sys
import pathlib
import numpy as np
import pandas as pd
from scipy.stats import spearmanr

REF = pathlib.Path(__file__).resolve().parent.parent / "reference"
COLDATA = sys.argv[1]
ORDER = ["Control", "Low", "Middle", "High"]
# LDH is released by damaged cells, so damage RAISES it; DNA content falls with
# cell loss, so damage LOWERS it. Every statistic below is signed accordingly.
DIRECTION = {"LDH": +1, "DNA": -1}


def load():
    cd = pd.read_csv(COLDATA)
    cd["barcode"] = cd.samplename.astype(str).str.strip()
    via = pd.read_csv(REF / "tggates_viability.csv", dtype={"barcode": str})
    cov = pd.read_csv(REF / "tggates_compound_covariates.csv")
    j = via.merge(cd[["barcode", "LDH", "DNA"]], on="barcode", how="left")
    j = j.merge(cov[["drugid", "stratum", "cluster_id", "cluster_size"]],
                on="drugid", how="left")
    j["dose_level"] = pd.Categorical(j.dose_level, ORDER, ordered=True)
    return j, cov


def rule(title):
    print("\n" + "=" * 70); print(title); print("=" * 70)


def identity_check(j):
    rule("1. IS VIABILITY THE SAME THING AS LDH?")
    b = j[j.viability.notna() & j.LDH.notna()]
    d = (b.viability - b.LDH).abs()
    print(f"  comparable arrays      : {len(b)}")
    print(f"  max |viability - LDH|  : {d.max()}")
    print(f"  rows differing         : {int((d > 1e-9).sum())}")
    print(f"  Pearson                : {np.corrcoef(b.viability, b.LDH)[0, 1]:.6f}")
    print(f"  Spearman               : {spearmanr(b.viability, b.LDH).statistic:.6f}")
    print(f"  IDENTICAL              : {bool((d < 1e-9).all())}")


def distribution(j):
    rule("2. DISTRIBUTION AND SCALE")
    for c in ("LDH", "DNA", "viability"):
        s = j[c]
        print(f"  {c:<10} n={s.notna().sum():<5} missing={s.isna().sum():<4} "
              f"min={s.min():<7} median={s.median():<7} "
              f"IQR={s.quantile(.25)}-{s.quantile(.75)} max={s.max()}")
    print("\n  CONTROL ROWS ONLY (the baseline convention and the noise floor):")
    ctl = j[j.dose_level == "Control"]
    for c in ("LDH", "DNA"):
        s = ctl[c].dropna()
        print(f"    {c:<4} n={len(s):<4} mean={s.mean():.3f} median={s.median():.3f} "
              f"SD={s.std():.3f} min={s.min()} max={s.max()}")
    print("    (mean of exactly 100.000 => values are PERCENT OF CONTROL,")
    print("     not raw absorbance and not fold-change)")

    print("\n  MISSINGNESS")
    print(f"    LDH missing: {int(j.LDH.isna().sum())} arrays")
    print(j[j.LDH.isna()][["drugid", "dose_level", "duration_h"]].to_string(index=False))
    dm = j.groupby("drugid").DNA.apply(lambda s: s.isna().mean())
    print(f"\n    DNA missing: {int(j.DNA.isna().sum())} arrays, and the structure is "
          f"by COMPOUND, all-or-nothing:")
    print(f"      complete: {int((dm == 0).sum())}   absent: {int((dm == 1).sum())}   "
          f"partial: {int(((dm > 0) & (dm < 1)).sum())}")
    k = j[j.drugid.isin(dm[dm < 1].index)]
    print("      within compounds that have DNA, missing by dose level:")
    print("       ", k.groupby("dose_level", observed=True).DNA.apply(
        lambda s: f"{s.isna().sum()}/{len(s)}").to_dict())
    absent = dm[dm == 1].index
    print("      the all-absent compounds by stratum:")
    print("       ", j[j.drugid.isin(absent)].groupby("stratum").drugid.nunique().to_dict())
    has2 = j.groupby("drugid").duration_h.apply(lambda s: (s == 2).any())
    print(f"      of those, how many have no 2h arm at all: "
          f"{int((~has2.reindex(absent)).sum())} of {len(absent)}")
    print("      (a duration-wise table looks like duration structure but is not:")
    print(f"       only {int(has2.sum())} of {len(has2)} compounds were run at 2h,")
    print("       and all of those have complete DNA)")


def null_threshold(sub, c):
    """95th percentile of the same extreme statistic computed on control arrays."""
    sign = DIRECTION[c]
    ctl = sub[sub.dose_level == "Control"]
    null = []
    for _, g in ctl.groupby("drugid"):
        x = g[c].values
        if len(x) < 3:
            continue
        ex = x.max() if sign > 0 else x.min()
        rest = (x.sum() - ex) / (len(x) - 1)
        null.append(sign * (ex - rest))
    return pd.Series(null)


def response(sub, c):
    """Per-compound response: most extreme treated array vs own control mean."""
    sign = DIRECTION[c]
    base = sub[sub.dose_level == "Control"].groupby("drugid")[c].mean()
    trt = sub[sub.dose_level != "Control"].groupby("drugid")[c]
    ext = trt.max() if sign > 0 else trt.min()
    return (sign * (ext - base)).dropna()


def dynamic_range(j, cov):
    rule("3. DYNAMIC RANGE, AGAINST A CONTROL-CALIBRATED THRESHOLD")
    out = {}
    for c in ("LDH", "DNA"):
        sub = j[j[c].notna()]
        null = null_threshold(sub, c)
        thr = null.quantile(.95)
        obs = response(sub, c)
        resp = obs > thr
        out[c] = (obs, resp, thr)
        print(f"\n  --{c}--  null n={len(null)}  median={null.median():.2f}  "
              f"95th={thr:.2f} (threshold)")
        print(f"    observed response: median={obs.median():.2f}  max={obs.max():.2f}")
        print(f"    RESPONDERS: {int(resp.sum())} / {len(obs)} ({resp.mean()*100:.0f}%)")
        st = cov.set_index("drugid").stratum.reindex(obs.index)
        print(pd.crosstab(st, resp.rename("responder")).to_string())

    print("\n  VARIANCE CONCENTRATION BY COMPOUND (share of total sum of squares)")
    for c in ("LDH", "DNA"):
        s = j[j[c].notna()]
        ss = (s[c] - s[c].mean()) ** 2
        contrib = ss.groupby(s.drugid).sum().sort_values(ascending=False)
        tot = ss.sum()
        shares = {f"top {k}": f"{contrib.head(k).sum()/tot*100:.1f}%"
                  for k in (1, 5, 10, 20)}
        print(f"    {c}: {shares}")
        print(f"       largest: " + ", ".join(
            f"{d} ({contrib[d]/tot*100:.0f}%)" for d in contrib.head(3).index))
    return out


def ceiling(df, c, label):
    """R^2 ceiling = 1 - replicate variance / total variance.

    Replicate variance uses n - n_groups degrees of freedom; see module docstring.
    """
    g = df.groupby(["drugid", "duration_h", "dose_level"], observed=True)[c]
    ss = ((df[c] - g.transform("mean")) ** 2).sum()
    dof = len(df) - g.ngroups
    nv, tv = ss / dof, df[c].var(ddof=1)
    print(f"    {label:<36} n={len(df):<5} total={tv:7.2f}  replicate={nv:6.2f}  "
          f"ceiling={max(0, 1 - nv / tv):.3f}")
    return nv, tv


def ceilings(j, resp_sets):
    rule("4. ACHIEVABLE R^2 GIVEN REPLICATE NOISE")
    for c in ("LDH", "DNA"):
        print(f"\n  --{c}--")
        s = j[j[c].notna()]
        ceiling(s, c, "all arrays")
        nv, tv = ceiling(s[s.dose_level != "Control"], c, "treated arrays only")
        if c in resp_sets:
            rs = resp_sets[c]
            t = s[s.dose_level != "Control"]
            ceiling(t[t.drugid.isin(rs)], c, "treated, responder compounds")
            ceiling(t[~t.drugid.isin(rs)], c, "treated, non-responder compounds")
        print(f"    replicate SD = {np.sqrt(nv):.2f} pp")
        print(f"    predicting the REPLICATE MEAN instead of single arrays halves")
        print(f"    the noise: ceiling = {max(0, 1 - (nv / 2) / tv):.3f}")


def dose_response(j):
    rule("5. DOSE-RESPONSE MONOTONICITY")
    print("  Spearman of dose level vs median readout, per compound.")
    print("  With 4 points, 50% would trend the right way by chance.\n")
    for c in ("LDH", "DNA"):
        sign = DIRECTION[c]
        rows = []
        for d, g in j[j[c].notna()].groupby("drugid"):
            med = g.groupby("dose_level", observed=True)[c].median().reindex(ORDER).dropna()
            if len(med) < 3:
                continue
            rows.append(spearmanr(np.arange(len(med)), med.values).statistic)
        r = pd.Series(rows).dropna()
        print(f"  {c}: assessable={len(r)}  damage direction={int((sign*r > 0).sum())} "
              f"({(sign*r > 0).mean()*100:.0f}%)  strong(|rho|>=0.8)="
              f"{int((sign*r >= 0.8).sum())}  opposite={int((sign*r < 0).sum())}  "
              f"flat={int((r == 0).sum())}")


def independence(j, resp_sets):
    rule("6. ARE LDH AND DNA INDEPENDENT?")
    k = j[j.LDH.notna() & j.DNA.notna()]
    print(f"  all arrays (n={len(k)})    : pearson {np.corrcoef(k.LDH, k.DNA)[0,1]:+.3f}  "
          f"spearman {spearmanr(k.LDH, k.DNA).statistic:+.3f}")
    w = k[k.dose_level != "Control"]
    print(f"  treated only (n={len(w)}) : pearson {np.corrcoef(w.LDH, w.DNA)[0,1]:+.3f}  "
          f"spearman {spearmanr(w.LDH, w.DNA).statistic:+.3f}")
    wc = k.groupby("drugid").apply(
        lambda g: np.corrcoef(g.LDH, g.DNA)[0, 1]
        if g.LDH.std() > 0 and g.DNA.std() > 0 else np.nan, include_groups=False)
    print(f"  within compound          : median {wc.median():+.3f}  "
          f"IQR {wc.quantile(.25):+.3f}..{wc.quantile(.75):+.3f}")
    a, b = resp_sets["LDH"], resp_sets["DNA"]
    idx = sorted(set(j[j.DNA.notna()].drugid))
    print(f"\n  responder agreement (n={len(idx)}):")
    print(pd.crosstab(pd.Series([d in a for d in idx], name="LDH_responder"),
                      pd.Series([d in b for d in idx], name="DNA_responder")).to_string())


def dna_detail(j, cov, obs, resp, thr):
    rule("7. DNA RESPONSE MAGNITUDE, SPREAD AND CLUSTER DISTRIBUTION")
    s = j[j.DNA.notna()]
    ctl, trt = s[s.dose_level == "Control"], s[s.dose_level != "Control"]
    rd = obs[resp]
    mn = trt.groupby("drugid").DNA.min().reindex(rd.index)
    print(f"  threshold={thr:.2f}   responders={len(rd)}/{len(obs)}\n")
    print("  delta (control mean - lowest treated array), percentage points:")
    print("   ", rd.describe(percentiles=[.1, .25, .5, .75, .9]).round(2).to_dict())
    print("\n  lowest DNA actually reached:")
    print("   ", mn.describe(percentiles=[.1, .25, .5, .75, .9]).round(2).to_dict())
    bands = pd.cut(mn, [0, 80, 85, 90, 95, 100, 200],
                   labels=["<80", "80-85", "85-90", "90-95", "95-100", ">100"])
    print("\n  banding of that minimum:")
    print("   ", bands.value_counts().reindex(
        ["<80", "80-85", "85-90", "90-95", "95-100", ">100"]).to_dict())
    print(f"    above 90% of control: {int((mn > 90).sum())} of {len(mn)}")
    print(f"    above 85% of control: {int((mn > 85).sum())} of {len(mn)}")
    print("\n  top 12 by delta:")
    print(pd.DataFrame({"delta": rd.round(1), "min_DNA": mn.round(1),
                        "stratum": cov.set_index("drugid").stratum.reindex(rd.index)}
                       ).sort_values("delta", ascending=False).head(12).to_string())

    print("\n  PER-ARRAY SPREAD:")
    rset = set(rd.index)
    for nm, x in (("control arrays", ctl.DNA),
                  ("treated, responder cpds", trt[trt.drugid.isin(rset)].DNA),
                  ("treated, non-responder", trt[~trt.drugid.isin(rset)].DNA)):
        print(f"    {nm:<26} n={len(x):<5} median={x.median():6.2f}  "
              f"IQR={x.quantile(.25):6.2f}-{x.quantile(.75):6.2f}  "
              f"[5,95]={x.quantile(.05):6.2f},{x.quantile(.95):6.2f}  min={x.min()}")

    print("\n  RESPONDERS ACROSS BUTINA CLUSTERS:")
    cl = cov.set_index("drugid")[["cluster_id", "cluster_size"]].reindex(obs.index)
    cl["responder"] = resp
    per = cl.groupby("cluster_id").responder.agg(["sum", "size"])
    print(f"    the {len(obs)} DNA compounds span {cl.cluster_id.nunique()} clusters")
    print(f"    clusters with >=1 responder : {int((per['sum'] > 0).sum())} of {len(per)}")
    print(f"    responders alone in cluster : "
          f"{int(cl[cl.responder & (cl.cluster_size == 1)].shape[0])} of {int(resp.sum())}")
    multi = per[per["size"] > 1]
    print(f"    multi-member clusters       : {len(multi)}  "
          f"wholly responder {int(((multi['sum'] == multi['size'])).sum())}  "
          f"wholly non-responder {int((multi['sum'] == 0).sum())}")
    top = cl[cl.responder].cluster_id.value_counts()
    print(f"    most responders in one cluster: {int(top.max())}; "
          f"top 5 clusters hold {top.head(5).sum()/resp.sum()*100:.0f}% of responders")


def main():
    j, cov = load()
    identity_check(j)
    distribution(j)
    dr = dynamic_range(j, cov)
    resp_sets = {c: set(o.index[r]) for c, (o, r, _) in dr.items()}
    ceilings(j, resp_sets)
    dose_response(j)
    independence(j, resp_sets)
    obs, resp, thr = dr["DNA"]
    dna_detail(j, cov, obs, resp, thr)


if __name__ == "__main__":
    main()
