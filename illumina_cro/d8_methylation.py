"""D8 · 开源甲基化分类器：表观遗传时钟 + 性别核验（n=1 客户报告）demo.

Illumina line ⑧ (5-Base genetic+5mC + EpiSign classifier) re-built platform-neutrally:
the downstream of any 5mC assay (450K/EPIC chip, EM-seq, ONT modkit, Illumina 5-Base)
is a per-CpG beta value table.  We project ONE client sample onto frozen,
published classifiers:

  F2 pretrained  Horvath 2013 pan-tissue clock (353 CpG, anti-log-linear transform)
                 Hannum 2013 blood clock (71 CpG)
                 Levine 2018 DNAm PhenoAge (513 CpG)
                 Zhang 2019 elastic-net clock (514 CpG, per-sample standardised)
                 weights pulled from the open `pyaging` model hub, applied in numpy
  F1 reference   GSE87571 (Johansson et al.; whole blood 450K, 14–94 y, released 2016)
                 = independent validation cohort + the "population" for age-acceleration
  QC             chrX/chrY probe-based sex inference vs annotated sex

Run:  python3 -m illumina_cro.d8_methylation
"""
from __future__ import annotations

import gzip
import io
import json
import os
import pickle

import numpy as np
import pandas as pd
import requests
from scipy import stats

from .common import CACHE, UA, download, outdir, write_summary

OUT = outdir("d8")
os.environ.setdefault("HF_HOME", str(CACHE / "hf"))
GSE = "GSE87571"
MATRIX = f"https://ftp.ncbi.nlm.nih.gov/geo/series/GSE87nnn/{GSE}/suppl/{GSE}_matrix1of2.txt.gz"
SERIES = f"https://ftp.ncbi.nlm.nih.gov/geo/series/GSE87nnn/{GSE}/matrix/{GSE}_series_matrix.txt.gz"
GPL = "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GPL13534&targ=self&form=text&view=data"
CLOCKS = {"horvath2013": "Horvath2013", "hannum": "Hannum2013", "dnamphenoage": "PhenoAge2018",
          "zhangen": "ZhangEN2019"}
CLIENT_SEED = 2026


# ------------------------------------------------------------------ pretrained clocks
def load_clocks():
    f = CACHE / "files" / "d8_clock_weights.pkl"
    if f.exists():
        return pickle.loads(f.read_bytes())
    import pyaging as pya
    out = {}
    for key, label in CLOCKS.items():
        m = pya.pred.load_clock(key, verbose=False)
        w = m.base_model.linear.weight.detach().numpy().ravel()
        b = float(m.base_model.linear.bias.detach().numpy().ravel()[0])
        out[label] = dict(features=list(m.features), weights=w, intercept=b,
                          post=m.postprocess_name, pre=m.preprocess_name,
                          citation=(m.metadata or {}).get("citation", ""))
    f.write_bytes(pickle.dumps(out))
    return out


def horvath_anti_trafo(x, adult_age=20):
    x = np.asarray(x, float)
    return np.where(x < 0, (1 + adult_age) * np.exp(x) - 1, (1 + adult_age) * x + adult_age)


def apply_clock(c, beta: pd.DataFrame):
    """beta: samples x CpG (already imputed).  returns predicted age per sample."""
    X = beta[c["features"]].values.astype(float)
    if c["pre"] == "scale_row":
        X = (X - X.mean(1, keepdims=True)) / X.std(1, ddof=1, keepdims=True)
    lin = X @ c["weights"] + c["intercept"]
    return horvath_anti_trafo(lin) if c["post"] == "anti_log_linear" else lin


# ------------------------------------------------------------------ data
def probe_chr():
    f = CACHE / "files" / "GPL13534_chr.tsv"
    if not f.exists():
        p = download(GPL, "GPL13534_table.txt")
        rows = []
        with open(p) as fh:
            hdr = None
            for line in fh:
                if line.startswith("ID\t"):
                    hdr = line.rstrip("\n").split("\t")
                    ic = hdr.index("CHR")
                    continue
                if hdr and not line.startswith(("#", "!")):
                    t = line.rstrip("\n").split("\t")
                    if len(t) > ic:
                        rows.append((t[0], t[ic]))
        pd.DataFrame(rows, columns=["ID", "CHR"]).to_csv(f, sep="\t", index=False)
    return pd.read_csv(f, sep="\t", dtype=str).set_index("ID")["CHR"]


def sample_meta():
    p = download(SERIES)
    rec = {}
    with gzip.open(p, "rt") as fh:
        for line in fh:
            if line.startswith("!series_matrix_table_begin"):
                break
            if line.startswith("!Sample_title"):
                rec["key"] = [x.strip('"').split(" ")[0] for x in line.rstrip("\n").split("\t")[1:]]
            elif line.startswith("!Sample_geo_accession"):
                rec["gsm"] = [x.strip('"') for x in line.rstrip("\n").split("\t")[1:]]
            elif line.startswith("!Sample_characteristics_ch1"):
                vals = [x.strip('"') for x in line.rstrip("\n").split("\t")[1:]]
                k = vals[0].split(":")[0].strip()
                rec[k] = [v.split(":", 1)[1].strip() if ":" in v else v for v in vals]
    m = pd.DataFrame(rec)
    m["age"] = pd.to_numeric(m["age"], errors="coerce")
    return m.set_index("key")


def stream_matrix(keep: set):
    """Stream the 1.4 GB beta matrix once; keep only clock + chrX/Y rows."""
    f = CACHE / "files" / f"{GSE}_matrix1_filtered.pkl"
    if f.exists():
        return pd.read_pickle(f)
    rows, header = [], None
    with requests.get(MATRIX, headers=UA, stream=True, timeout=1200) as r:
        r.raise_for_status()
        gz = gzip.GzipFile(fileobj=r.raw)
        for raw in io.TextIOWrapper(gz):
            if header is None:
                header = raw.rstrip("\n").split("\t")
                continue
            pid = raw[:raw.find("\t")]
            if pid in keep:
                rows.append(raw.rstrip("\n").split("\t"))
    df = pd.DataFrame(rows, columns=header).set_index(header[0])
    betacols = [c for c in df.columns if not c.endswith(".1")]
    df = df[betacols].replace("NA", np.nan).astype(float)
    df.to_pickle(f)
    return df


# ------------------------------------------------------------------ analysis
def infer_sex(beta_t, chrs):
    y = [p for p in beta_t.columns if chrs.get(p) == "Y"]
    x = [p for p in beta_t.columns if chrs.get(p) == "X"]
    yfrac = beta_t[y].notna().mean(axis=1)              # detection-p masked => females lose chrY
    ymed = beta_t[y].median(axis=1)
    xmid = ((beta_t[x] > 0.2) & (beta_t[x] < 0.8)).mean(axis=1)   # X-inactivation -> intermediate betas
    # unsupervised 2-cluster split on chrY signal (no labels used)
    v = yfrac.values
    thr = (np.percentile(v, 10) + np.percentile(v, 90)) / 2
    for _ in range(20):
        lo, hi = v[v < thr].mean(), v[v >= thr].mean()
        thr = (lo + hi) / 2
    pred = np.where(yfrac >= thr, "Male", "Female")
    return pd.DataFrame({"y_probe_callrate": yfrac, "y_median_beta": ymed,
                         "x_intermediate_frac": xmid, "sex_pred": pred}), len(x), len(y), thr


def main():
    print("[D8] clocks ...")
    clocks = load_clocks()
    feats = set().union(*[set(c["features"]) for c in clocks.values()])
    pd.concat([pd.DataFrame({"clock": k, "cpg": c["features"], "weight": c["weights"]}).assign(intercept=c["intercept"])
               for k, c in clocks.items()]).to_csv(OUT / "clock_coefficients.csv", index=False)

    print("[D8] annotation + metadata ...")
    chrs = probe_chr()
    meta = sample_meta()
    keep = feats | set(chrs.index[chrs.isin(["X", "Y"])])
    print(f"  rows to keep: {len(keep)}; streaming {MATRIX.split('/')[-1]} ...")
    beta = stream_matrix(keep)
    beta_t = beta.T                                  # samples x probes
    beta_t = beta_t.loc[beta_t.index.intersection(meta.index)]
    meta = meta.loc[beta_t.index]
    ok = meta["age"].notna() & meta["gender"].isin(["Male", "Female"])
    n_drop = int((~ok).sum())                       # samples lacking age/sex annotation
    meta, beta_t = meta[ok], beta_t.loc[ok[ok].index]
    print(f"  samples: {len(beta_t)}, probes kept: {beta_t.shape[1]}")

    # client: one held-out sample
    rng = np.random.default_rng(CLIENT_SEED)
    client = rng.choice(beta_t.index.values)
    cohort = beta_t.drop(index=client)

    # sex QC
    sex, nx, ny, thr = infer_sex(beta_t, chrs)
    sex["sex_annot"] = meta["gender"]
    sex_acc = float((sex.sex_pred == sex.sex_annot).mean())

    # clocks: impute missing CpGs / NA with COHORT means (client excluded)
    preds, coverage = {}, {}
    mu = cohort.mean()
    for name, c in clocks.items():
        f = c["features"]
        present = [p for p in f if p in beta_t.columns]
        X = beta_t.reindex(columns=f)
        na_frac = float(X.isna().values.mean())
        X = X.fillna(mu.reindex(f)).fillna(0.5)      # absent probe -> 0.5 (none expected on 450K)
        preds[name] = apply_clock(c, X)
        coverage[name] = dict(n_cpg=len(f), on_array=len(present), na_or_missing_frac=round(na_frac, 4))
    P = pd.DataFrame(preds, index=beta_t.index)
    P["age"] = meta["age"].values
    P["sex"] = meta["gender"].values
    P["gsm"] = meta["gsm"].values
    P.to_csv(OUT / "cohort_clock_predictions.csv")

    # cross-check numpy implementation against pyaging's own forward pass on 5 samples
    xcheck = None
    try:
        import anndata as ad
        import pyaging as pya
        sub = beta_t.iloc[:5].reindex(columns=sorted(feats)).fillna(mu.reindex(sorted(feats)))
        a = ad.AnnData(sub.values.astype(np.float32), obs=pd.DataFrame(index=sub.index.astype(str)),
                       var=pd.DataFrame(index=sub.columns))
        pya.pred.predict_age(a, ["horvath2013", "hannum", "dnamphenoage"], verbose=False)
        xcheck = {lab: float(np.max(np.abs(a.obs[k].values - P.loc[sub.index, lab].values)))
                  for k, lab in [("horvath2013", "Horvath2013"), ("hannum", "Hannum2013"),
                                 ("dnamphenoage", "PhenoAge2018")] if k in a.obs}
    except Exception as e:  # noqa
        xcheck = f"skipped: {e}"
    print("  pyaging cross-check max|Δ| (years):", xcheck)

    # metrics on cohort (client excluded)
    C = P.drop(index=client)
    metrics, accel = {}, {}
    for name in clocks:
        r = stats.pearsonr(C[name], C.age).statistic
        mae = float(np.mean(np.abs(C[name] - C.age)))
        medae = float(np.median(np.abs(C[name] - C.age)))
        b1, b0 = np.polyfit(C.age, C[name], 1)
        resid = C[name] - (b1 * C.age + b0)
        accel[name] = (b1, b0, resid)
        t = stats.ttest_ind(resid[C.sex == "Male"], resid[C.sex == "Female"])
        metrics[name] = dict(pearson_r=round(float(r), 3), MAE_years=round(mae, 2), MedAE_years=round(medae, 2),
                             mean_bias_years=round(float((C[name] - C.age).mean()), 2),
                             slope=round(float(b1), 3),
                             male_minus_female_accel_years=round(float(resid[C.sex == "Male"].mean()
                                                                      - resid[C.sex == "Female"].mean()), 2),
                             male_vs_female_p=float(t.pvalue))
    pd.DataFrame(metrics).T.to_csv(OUT / "clock_validation_metrics.csv")

    # client report
    cr = {"sample": client, "gsm": P.loc[client, "gsm"], "chronological_age": float(P.loc[client, "age"]),
          "annotated_sex": P.loc[client, "sex"], "inferred_sex": sex.loc[client, "sex_pred"],
          "sex_check": "PASS" if sex.loc[client, "sex_pred"] == P.loc[client, "sex"] else "MISMATCH",
          "chrY_probe_callrate": round(float(sex.loc[client, "y_probe_callrate"]), 3), "clocks": {}}
    for name, c in clocks.items():
        b1, b0, resid = accel[name]
        f = c["features"]
        na = float(beta_t.loc[client].reindex(f).isna().mean())
        ac = float(P.loc[client, name] - (b1 * P.loc[client, "age"] + b0))
        cr["clocks"][name] = dict(predicted_age=round(float(P.loc[client, name]), 1),
                                  delta_vs_chrono=round(float(P.loc[client, name] - P.loc[client, "age"]), 1),
                                  age_acceleration_resid=round(ac, 2),
                                  accel_percentile_in_cohort=round(float(stats.percentileofscore(resid, ac)), 1),
                                  cpg_imputed_frac=round(na, 4),
                                  clock_MAE_in_cohort=metrics[name]["MAE_years"])
    (OUT / "client_report.json").write_text(json.dumps(cr, indent=2, ensure_ascii=False))
    sex.to_csv(OUT / "sex_inference.csv")

    # figure
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig, axs = plt.subplots(1, len(clocks) + 1, figsize=(4 * (len(clocks) + 1), 3.8))
    for ax, name in zip(axs, clocks):
        ax.scatter(C.age, C[name], s=6, c=np.where(C.sex == "Male", "#2e86c1", "#c0392b"), alpha=.6, lw=0)
        ax.scatter([P.loc[client, "age"]], [P.loc[client, name]], s=90, marker="*", c="gold", ec="k", zorder=5,
                   label="client n=1")
        lim = [0, 105]
        ax.plot(lim, lim, "k--", lw=.8)
        ax.set_xlim(lim); ax.set_ylim(lim)
        m = metrics[name]
        ax.set_title(f"{name}\nr={m['pearson_r']}  MAE={m['MAE_years']} y", fontsize=9)
        ax.set_xlabel("chronological age")
    axs[0].set_ylabel("DNAm predicted age")
    axs[0].legend(fontsize=7, loc="upper left")
    ax = axs[-1]
    ax.scatter(sex.y_probe_callrate, sex.x_intermediate_frac,
               c=np.where(sex.sex_annot == "Male", "#2e86c1", "#c0392b"), s=8, lw=0)
    ax.axvline(thr, ls="--", c="k", lw=.8)
    ax.set_xlabel("chrY probe call-rate"); ax.set_ylabel("chrX intermediate-β fraction")
    ax.set_title(f"sex inference: acc={sex_acc:.3f}", fontsize=9)
    fig.suptitle(f"{GSE} independent whole-blood 450K cohort (n={len(C)}) + held-out client", fontsize=10)
    fig.tight_layout()
    fig.savefig(OUT / "clock_validation.png", dpi=150)
    plt.close(fig)

    best = min(metrics, key=lambda k: metrics[k]["MAE_years"])
    print("[D8] metrics:", json.dumps(metrics, indent=0))
    write_summary(
        "d8",
        title="D8 · 开源甲基化分类器：表观遗传时钟 + 性别核验（单样本报告）",
        business_line="⑧ 5-Base 遗传+甲基化 / EpiSign 表观分型（平台中立替代：任何 5mC 检测的下游 β 值）",
        client_sample=f"{GSE} 中随机留出的 1 例全血 450K 样本（{client} / {cr['gsm']}，{cr['annotated_sex']}，{cr['chronological_age']:.0f} 岁）",
        inputs="单样本 CpG β 值表（450K/EPIC 芯片；EM-seq / ONT modkit / 5-Base 甲基化百分比同构）",
        pretrained_assets=["Horvath 2013 泛组织时钟（353 CpG）", "Hannum 2013 血液时钟（71 CpG）",
                           "Levine 2018 DNAm PhenoAge（513 CpG）", "Zhang 2019 弹性网络时钟（514 CpG）",
                           "权重来自开源 pyaging 模型库，numpy 中独立实现并与 pyaging 前向结果交叉核对",
                           f"{GSE} 独立全血队列（{len(C)} 例，14–94 岁）作为加速度参照人群"],
        methods=["流式下载 1.4 GB β 矩阵，仅保留时钟 CpG + chrX/chrY 探针",
                 "缺失 CpG 用参照队列均值填补（客户样本不参与均值计算）并报告填补比例",
                 "Horvath 反对数-线性逆变换（adult_age=20）；Zhang 按样本内标准化",
                 "年龄加速度 = 预测年龄对实际年龄线性回归残差；客户残差在队列中的百分位",
                 "性别推断：chrY 探针检出率（无监督阈值）+ chrX 中间甲基化比例，与注释性别比对"],
        key_results=[
            "独立验证：" + "；".join(f"{k} r={v['pearson_r']}, MAE={v['MAE_years']} 岁" for k, v in metrics.items()),
            f"最佳 MAE：{best}（{metrics[best]['MAE_years']} 岁）；系统偏差（均值）："
            + "、".join(f"{k} {v['mean_bias_years']:+}" for k, v in metrics.items()),
            "已知生物学检验（男性加速度高于女性）：" + "、".join(
                f"{k} {v['male_minus_female_accel_years']:+} 岁(p={v['male_vs_female_p']:.1g})" for k, v in metrics.items()),
            f"性别推断准确率 {sex_acc:.3f}（{len(sex)} 例；chrX {nx} / chrY {ny} 探针）",
            f"客户 n=1：实际 {cr['chronological_age']:.0f} 岁；" + "；".join(
                f"{k} 预测 {v['predicted_age']} 岁（加速度 {v['age_acceleration_resid']:+} 岁，队列百分位 {v['accel_percentile_in_cohort']}）"
                for k, v in cr["clocks"].items()) + f"；性别核验 {cr['sex_check']}",
        ],
        validation={"cohort": GSE, "n_cohort": int(len(C)), "n_dropped_no_annotation": n_drop, "metrics": metrics, "sex_accuracy": sex_acc,
                    "cpg_coverage": coverage, "pyaging_crosscheck_max_abs_diff_years": xcheck,
                    "training_overlap": {"Horvath2013": "未包含（GSE87571 于 2016 公开，晚于 Horvath 2013 训练集）",
                                         "Hannum2013": "未包含（训练集为 GSE40279）",
                                         "PhenoAge2018": "未包含（训练集为 InCHIANTI）",
                                         "ZhangEN2019": "可能重叠（Zhang 2019 训练集纳入多个公共 GEO 血液队列，未逐一核实）"}},
        deliverables=["cohort_clock_predictions.csv", "clock_validation_metrics.csv", "clock_coefficients.csv",
                      "sex_inference.csv", "client_report.json", "clock_validation.png"],
        limitations=["未做 Horvath 原文的 BMIQ 金标准归一化，导致系统偏差；生产环境需统一归一化流程",
                     "EpiSign 孟德尔病表观签名参考库为受限数据，本 demo 未覆盖罕见病表观分型",
                     "仅血液；跨组织/跨平台（EM-seq、ONT、5-Base）需各自的 β 值校准与探针映射",
                     "年龄加速度为研究性指标，不作临床诊断；单样本无法评估技术重复误差",
                     "ZhangEN 以时钟特征子集做样本内标准化（pyaging 近似），与原文全阵列标准化不同，导致斜率偏离（r 高但 MAE 偏大）",
                     "PhenoAge 设计目标是表型/死亡风险年龄而非实际年龄，系统性偏低属预期"],
        honesty=[["时钟在独立队列上与实际年龄高度相关（r/MAE 实测）", "rigorous"],
                 ["男性加速度高于女性（已知生物学，Horvath/Hannum 显著复现，PhenoAge/Zhang 未显著）", "rigorous"],
                 ["chrY 探针性别推断准确率", "rigorous"],
                 ["客户的年龄加速度反映其健康风险", "hypothesis"],
                 ["可替代 EpiSign 罕见病表观诊断", "demo-only"]],
    )
    print("[D8] done ->", OUT)


if __name__ == "__main__":
    main()
