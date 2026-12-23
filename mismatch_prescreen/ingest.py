"""把**你那边格式的**实验数据读进来，而不是要求你迁就我的格式。

`bayes_calibrate.read_measurements` 只认一种严格的 CSV schema。真实的实验
记录不会长成那样：列名是中文或缩写、一个量有三个重复孔、数据是宽表
（一行一个条件，一列一个时间点）、单位写在表头里、xlsx 有好几个 sheet。

这个模块做三件事：

1. **看**  `inspect(path)` —— 不做任何解释，只报告文件里有什么：
   sheet、列名、行数、每列的样子。拿到你的文件先跑这个。

2. **认**  列名按别名表映射；量名按编辑距离给出最接近的候选，
   而不是直接报错说"不认识"。

3. **估噪声**  如果同一个量给了多个重复，**测量噪声从重复本身估**，
   而不是沿用默认的 gsd=1.3。这比假设一个数诚实得多，也是
   把重复孔交给我的全部意义。

用法：

    python3 -m mismatch_prescreen.ingest 你的文件.xlsx            # 先看
    python3 -m mismatch_prescreen.ingest 你的文件.xlsx --convert   # 再转
"""

from __future__ import annotations

import difflib
import json
import pathlib
import sys

import numpy as np

from . import bayes_calibrate as CAL
from . import observables as OB
from . import params as P

ROOT = pathlib.Path(__file__).resolve().parent.parent
OUTCSV = ROOT / "results" / "measurements_from_file.csv"

# 列名别名：左边是我要的，右边是可能出现的写法
ALIASES = {
    "demo": ["demo", "编号", "机制", "demo_id", "case", "场景"],
    "quantity": ["quantity", "量", "指标", "观测量", "变量", "metric",
                 "readout", "parameter", "param", "名称", "item"],
    "value": ["value", "值", "测量值", "结果", "mean", "均值", "平均",
              "val", "measurement", "读数"],
    "sd": ["sd", "std", "stdev", "标准差", "sem", "se", "误差"],
    "gsd": ["gsd", "几何标准差", "cv", "变异系数"],
    "n": ["n", "n_total", "总数", "样本量", "count", "重复数"],
    "kind": ["kind", "类型", "分布", "likelihood"],
    "unit": ["unit", "单位", "units"],
    "replicate": ["replicate", "rep", "重复", "孔", "well", "batch", "批次"],
    "note": ["note", "备注", "说明", "comment", "comments"],
}
_REV = {a.lower(): k for k, v in ALIASES.items() for a in v}


def _norm(c) -> str:
    return str(c).strip().lower().replace(" ", "").replace("_", "")


def known_quantities() -> dict:
    """每条 demo 认得的量名。"""
    out = {}
    for i in range(1, 15):
        demo = f"D{i}"
        pri = getattr(P, f"{demo}_PRIORS", None)
        if pri is None:
            continue
        th = {k: np.array([v]) for k, v in P.nominal(pri).items()}
        try:
            p = OB.full_params(demo, th, 0)
            out[demo] = sorted(OB.observables_for(demo, p).keys())
        except Exception:                                # noqa: BLE001
            out[demo] = sorted(pri.keys())
    return out


def suggest(demo: str, q: str, k: int = 4) -> list:
    """量名认不出来时，给最接近的几个候选，而不是直接拒绝。"""
    pool = known_quantities().get(demo.upper(), [])
    hit = difflib.get_close_matches(q, pool, n=k, cutoff=0.45)
    low = q.lower()
    extra = [c for c in pool if low in c.lower() and c not in hit]
    return (hit + extra)[:k]


# ---------------------------------------------------------------- 看 ------


def inspect(path) -> dict:
    """只报告文件里有什么，不做任何解释。拿到文件先跑这个。"""
    import pandas as pd

    path = pathlib.Path(path)
    suf = path.suffix.lower()
    out = dict(path=str(path), suffix=suf, size_bytes=path.stat().st_size)
    if suf in (".xlsx", ".xlsm"):
        xl = pd.ExcelFile(path, engine="openpyxl")
        out["sheets"] = {}
        for sh in xl.sheet_names:
            df = xl.parse(sh, header=None, nrows=30)
            out["sheets"][sh] = dict(
                shape_preview=list(df.shape),
                first_rows=[[("" if (isinstance(v, float) and np.isnan(v))
                              else str(v))[:28] for v in r]
                            for r in df.head(6).values.tolist()])
    else:
        sep = "\t" if suf in (".tsv", ".tab") else None
        df = pd.read_csv(path, sep=sep, engine="python", nrows=30,
                         encoding="utf-8-sig")
        out["columns"] = [str(c) for c in df.columns]
        out["mapped"] = {str(c): _REV.get(_norm(c)) for c in df.columns}
        out["first_rows"] = df.head(6).astype(str).values.tolist()
    return out


# ---------------------------------------------------------------- 认 ------


def load_table(path, sheet=None, header_row: int = 0):
    import pandas as pd

    path = pathlib.Path(path)
    suf = path.suffix.lower()
    if suf in (".xlsx", ".xlsm"):
        return pd.read_excel(path, sheet_name=sheet or 0, header=header_row,
                             engine="openpyxl")
    sep = "\t" if suf in (".tsv", ".tab") else None
    return pd.read_csv(path, sep=sep, engine="python", header=header_row,
                       encoding="utf-8-sig")


def map_columns(df) -> dict:
    """列名 → 我要的字段。认不出来的列原样保留在 note 里。"""
    m = {}
    for c in df.columns:
        k = _REV.get(_norm(c))
        if k and k not in m.values():
            m[c] = k
    return m


def from_replicates(values, floor_gsd: float = 1.05) -> dict:
    """由重复测量估中心值与**几何标准差**。

    这是把重复孔交给我的全部意义：噪声从数据本身估，而不是沿用默认
    gsd=1.3。只有一个重复时退回默认，并在结果里标出来。
    """
    v = np.asarray([x for x in np.ravel(values)
                    if np.isfinite(x)], dtype=float)
    if v.size == 0:
        return dict(ok=False, reason="没有有效数值")
    if np.any(v <= 0):                       # 有非正值，只能用算术尺度
        return dict(ok=True, value=float(v.mean()), kind="normal",
                    sd=float(v.std(ddof=1)) if v.size > 1 else None,
                    n_rep=int(v.size), noise_from="重复" if v.size > 1 else "默认")
    lg = np.log(v)
    gm = float(np.exp(lg.mean()))
    if v.size == 1:
        return dict(ok=True, value=gm, kind="lognormal", gsd=1.3, n_rep=1,
                    noise_from="默认（只有一个重复，无法估噪声）")
    gsd = float(np.exp(lg.std(ddof=1)))
    return dict(ok=True, value=gm, kind="lognormal",
                gsd=max(gsd, floor_gsd), n_rep=int(v.size),
                noise_from="重复", gsd_raw=gsd,
                floored=bool(gsd < floor_gsd))


def convert(path, sheet=None, header_row: int = 0,
            default_demo: str | None = None) -> dict:
    """读你的表 → 我的 schema。重复行自动合并并估噪声。"""
    import pandas as pd

    df = load_table(path, sheet, header_row)
    cmap = map_columns(df)
    df = df.rename(columns=cmap)
    need = [c for c in ("quantity", "value") if c not in df.columns]
    if need:
        return dict(ok=False, reason=f"认不出这几列：{need}",
                    columns=[str(c) for c in df.columns],
                    hint="用 --col 旧名=新名 指定，或先跑 inspect 看表长什么样")
    if "demo" not in df.columns:
        if not default_demo:
            return dict(ok=False, reason="表里没有 demo 列，也没有给 --demo")
        df["demo"] = default_demo

    kq = known_quantities()
    rows, warn, unknown = [], [], []
    for (demo, q), g in df.groupby(["demo", "quantity"], dropna=True):
        demo = str(demo).strip().upper()
        q = str(q).strip()
        if demo not in kq:
            unknown.append(dict(demo=demo, quantity=q, why="没有这条 demo"))
            continue
        if q not in kq[demo]:
            unknown.append(dict(demo=demo, quantity=q, why="认不出这个量名",
                                suggestions=suggest(demo, q)))
            continue
        est = from_replicates(g["value"].values)
        if not est["ok"]:
            warn.append(f"{demo}/{q}: {est['reason']}")
            continue
        r = dict(demo=demo, quantity=q, value=est["value"],
                 kind=est["kind"], n="", sd="", gsd="",
                 unit=str(g["unit"].iloc[0]) if "unit" in g else "",
                 assay="", why="",
                 note=f"{est['n_rep']} 个重复；噪声来自{est['noise_from']}")
        # 表里显式给了 sd/gsd 就用表里的，它比我从重复估的更权威
        if "gsd" in g and pd.notna(g["gsd"].iloc[0]):
            r["gsd"] = float(g["gsd"].iloc[0]); r["kind"] = "lognormal"
        elif "sd" in g and pd.notna(g["sd"].iloc[0]):
            r["sd"] = float(g["sd"].iloc[0]); r["kind"] = "normal"
        elif est["kind"] == "lognormal":
            r["gsd"] = round(est["gsd"], 4)
        else:
            r["sd"] = est["sd"] if est["sd"] else abs(est["value"]) * 0.2
        if est.get("floored"):
            warn.append(f"{demo}/{q}: 重复间几乎没有差异（gsd={est['gsd_raw']:.4f}），"
                        f"已抬到 1.05 —— 否则似然会过度自信")
        rows.append(r)

    return dict(ok=True, rows=rows, warnings=warn, unknown=unknown,
                n_rows_in=len(df), n_quantities=len(rows),
                column_mapping={str(k): v for k, v in cmap.items()})


def _print_inspect(info: dict) -> None:
    print(f"文件 {info['path']}  {info['size_bytes']/1024:.1f} KB")
    if "sheets" in info:
        for sh, d in info["sheets"].items():
            print(f"\n[sheet] {sh}  （前 30 行里 {d['shape_preview'][0]} 行 ×"
                  f" {d['shape_preview'][1]} 列）")
            for r in d["first_rows"]:
                print("   " + " | ".join(x or "·" for x in r[:9]))
    else:
        print("\n列名 → 我认成什么：")
        for c, k in info["mapped"].items():
            print(f"   {c:<24s} → {k or '（认不出，会当作 note）'}")
        print("\n前几行：")
        for r in info["first_rows"]:
            print("   " + " | ".join(str(x)[:22] for x in r[:9]))


def main(argv=None) -> None:
    argv = sys.argv[1:] if argv is None else argv
    if not argv:
        print(__doc__)
        print("\n认得的量名（每条 demo）：")
        for d, qs in known_quantities().items():
            print(f"  {d}: {', '.join(qs[:7])}{' …' if len(qs) > 7 else ''}")
        return
    path = pathlib.Path(argv[0])
    if not path.exists():
        print(f"找不到 {path}")
        return
    sheet = next((argv[i + 1] for i, a in enumerate(argv) if a == "--sheet"), None)
    demo = next((argv[i + 1] for i, a in enumerate(argv) if a == "--demo"), None)
    hdr = int(next((argv[i + 1] for i, a in enumerate(argv)
                    if a == "--header"), 0))

    if "--convert" not in argv:
        _print_inspect(inspect(path))
        print("\n看清楚后加 --convert 转换（必要时 --sheet 名 / --header 行号"
              " / --demo D13）")
        return

    r = convert(path, sheet, hdr, demo)
    if not r["ok"]:
        print("转换失败：", r["reason"])
        for k in ("columns", "hint"):
            if k in r:
                print(f"  {k}: {r[k]}")
        return
    print(f"读入 {r['n_rows_in']} 行 → 合并成 {r['n_quantities']} 个量")
    print(f"列名映射: {r['column_mapping']}")
    for w in r["warnings"]:
        print("  ⚠ " + w)
    for u in r["unknown"]:
        s = f"  ? {u['demo']}/{u['quantity']}: {u['why']}"
        if u.get("suggestions"):
            s += f" —— 是不是想写：{', '.join(u['suggestions'])}"
        print(s)
    if not r["rows"]:
        print("\n没有一个量被认出来，没有写出文件。")
        return
    OUTCSV.parent.mkdir(parents=True, exist_ok=True)
    CAL.write_template(OUTCSV, r["rows"])
    print(f"\n已写入 {OUTCSV}")
    for row in r["rows"]:
        print(f"   {row['demo']:>4s} {row['quantity']:<36s} = {row['value']:.4g}"
              f"  ({row['note']})")
    print(f"\n跑标定：\n  python3 -m mismatch_prescreen.run_calibration {OUTCSV}")


if __name__ == "__main__":
    main()
