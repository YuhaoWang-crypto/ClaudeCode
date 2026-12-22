"""把真实测量接进来：先验 → 后验，并重算决策（贝叶斯标定）。

与 `calibrate.py` 的分工：那一个把**名义参数**钉在两三个锚点上（最小二乘，
一次性，给出一组点估计）；这一个处理**整个先验分布**，给出后验与决策变化。
两者都叫"标定"，但一个是点拟合，一个是分布更新。

前十四条 demo 给出的每一个概率都**条件于未经标定的先验**。这个模块做的是
把那句免责声明消掉的那一步：给定若干条真实测量，更新先验，重算
P(失配)、EVPPI 与最优动作，并给出"决策有没有被改变"的答案。

## 为什么用重要性重加权，而不是 MCMC

机制模型一次求值要解 ODE 或不动点，MCMC 动辄几十万次求值，跑不动。
但我们已经有了先验样本 theta 和它们的模型输出。于是：

    w_i ∝ L(data | theta_i)          后验 ≈ 按 w 加权的先验样本

一次模型求值都不用重跑（观测量若已缓存），代价只是 ESS 下降。

## ESS 是这里最重要的那个数

有效样本量 ESS = (Σw)² / Σw²。它衡量"后验实际上用了多少个样本"。

  ESS 还不错（比如 > 200）    后验可信
  ESS 很小（比如 < 30）       **先验和数据不相容** —— 这不是"后验很窄"，
                              而是"先验里几乎没有能解释这组数据的参数"。
                              这时正确的反应是改模型或改先验，不是报告后验。

所以本模块**先做先验预测检验**：观测值若落在先验预测分布的极端尾部，
直接标红，不往下算。这一步比后验本身更有用 —— 它是模型被证伪的信号。
"""

from __future__ import annotations

import csv
import json
import pathlib

import numpy as np

ROOT = pathlib.Path(__file__).resolve().parent.parent
RESULTS = ROOT / "results"


# ---------------------------------------------------------------- 似然 ----


def _loglik_normal(pred: np.ndarray, value: float, sd: float) -> np.ndarray:
    """正态似然（用于已经在合适尺度上的量）。"""
    return -0.5 * ((pred - value) / sd) ** 2


def _loglik_lognormal(pred: np.ndarray, value: float, gsd: float) -> np.ndarray:
    """对数正态似然（浓度、速率、刚度这些正的量，误差是倍数而不是加数）。

    gsd 是几何标准差：gsd=1.3 表示"大概 ±30%"。
    """
    pred = np.maximum(np.asarray(pred, float), 1e-300)
    if value <= 0:
        return np.full(pred.shape, -np.inf)
    return -0.5 * (np.log(pred / value) / np.log(gsd)) ** 2


def _loglik_binomial(pred: np.ndarray, k: float, n: float) -> np.ndarray:
    """二项似然（比例型观测：k 个事件 / n 次）。pred 是预测的比例。"""
    p = np.clip(np.asarray(pred, float), 1e-12, 1 - 1e-12)
    return k * np.log(p) + (n - k) * np.log1p(-p)


LIKELIHOODS = {
    "normal": _loglik_normal,
    "lognormal": _loglik_lognormal,
    "binomial": _loglik_binomial,
}


# ------------------------------------------------------- 先验预测检验 ----


def prior_predictive_check(pred: np.ndarray, value: float,
                           kind: str = "lognormal") -> dict:
    """观测值在先验预测分布里的位置。**这一步在标定之前跑。**

    返回的 `tail_p` 是双侧尾概率。很小就意味着先验（或模型）和数据不相容：
    这时后验是没有意义的，应当回头改模型。
    """
    pred = np.asarray(pred, float)
    ok = np.isfinite(pred)
    pred = pred[ok]
    if pred.size == 0:
        return dict(ok=False, reason="模型在所有先验样本上都求不出值")
    frac_below = float((pred < value).mean())
    tail = 2.0 * min(frac_below, 1.0 - frac_below)
    q = [float(np.quantile(pred, x)) for x in (0.025, 0.25, 0.5, 0.75, 0.975)]
    inside = q[0] <= value <= q[-1]
    return dict(ok=True, observed=float(value), tail_p=float(tail),
                quantile_of_observed=frac_below,
                prior_pred_quantiles=q, inside_95=bool(inside),
                verdict=("相容" if tail > 0.10 else
                         "边缘" if tail > 0.01 else "不相容 —— 先回头看模型"))


# ----------------------------------------------------------- 重加权 ----


def weights_from_observations(obs: list, predictions: dict) -> dict:
    """由若干条观测算重要性权重。

    obs 的每一项：
      dict(quantity=..., value=..., sd 或 gsd 或 (k,n)=..., kind=...)
    predictions[quantity] 是该量在每个先验样本上的预测值（长度 n 的数组）。
    """
    n = len(next(iter(predictions.values())))
    ll = np.zeros(n)
    used, skipped, checks = [], [], {}
    for o in obs:
        q = o["quantity"]
        if q not in predictions:
            skipped.append(dict(quantity=q, reason="模型里没有这个可观测量"))
            continue
        pred = np.asarray(predictions[q], float)
        kind = o.get("kind", "lognormal")
        checks[q] = prior_predictive_check(pred, o.get("value", np.nan), kind)
        if kind == "binomial":
            ll_i = _loglik_binomial(pred, o["k"], o["n"])
        elif kind == "normal":
            ll_i = _loglik_normal(pred, o["value"], o["sd"])
        else:
            ll_i = _loglik_lognormal(pred, o["value"], o["gsd"])
        ll_i = np.where(np.isfinite(ll_i), ll_i, -np.inf)
        ll = ll + ll_i
        used.append(q)

    bad = ~np.isfinite(ll)
    ll = np.where(bad, -np.inf, ll)
    if np.all(bad):
        return dict(ok=False, reason="所有先验样本的似然都是 0 —— 先验与数据不相容",
                    checks=checks, used=used, skipped=skipped)
    w = np.exp(ll - np.nanmax(ll[~bad]))
    w = np.where(np.isfinite(w), w, 0.0)
    s = w.sum()
    if s <= 0:
        return dict(ok=False, reason="权重全为 0", checks=checks,
                    used=used, skipped=skipped)
    w = w / s
    ess = float(1.0 / np.sum(w ** 2))
    return dict(ok=True, w=w, ess=ess, ess_frac=float(ess / n), n_prior=n,
                checks=checks, used=used, skipped=skipped,
                max_weight=float(w.max()),
                verdict=("可用" if ess >= 200 else
                         "勉强，结论要留余地" if ess >= 30 else
                         "不可用 —— 先验与数据不相容，应当改模型而不是报告后验"))


# --------------------------------------------------------- 加权统计 ----


def wquantile(x: np.ndarray, w: np.ndarray, q) -> float | list:
    """加权分位数。"""
    x = np.asarray(x, float)
    w = np.asarray(w, float)
    ok = np.isfinite(x) & np.isfinite(w)
    x, w = x[ok], w[ok]
    i = np.argsort(x)
    x, w = x[i], w[i]
    c = np.cumsum(w) / w.sum()
    single = np.ndim(q) == 0
    qs = np.atleast_1d(q)
    out = [float(np.interp(qq, c, x)) for qq in qs]
    return out[0] if single else out


def posterior_summary(gaps: np.ndarray, w: np.ndarray, delta_star: float,
                      two_sided: bool = False) -> dict:
    """后验下的落差分布与失配概率。"""
    g = np.asarray(gaps, float)
    ok = np.isfinite(g)
    gg, ww = g[ok], np.asarray(w, float)[ok]
    ww = ww / ww.sum()
    mism = (np.abs(gg) > delta_star) if two_sided else (gg > delta_star)
    p = float(np.sum(ww * mism))
    ess = float(1.0 / np.sum(ww ** 2))
    se = float(np.sqrt(max(p * (1 - p), 0.0) / max(ess, 1.0)))
    return dict(p_mismatch=p, ci=[p - 1.96 * se, p + 1.96 * se],
                ess=ess,
                gap_quantiles=wquantile(gg, ww, [0.05, 0.25, 0.5, 0.75, 0.95]),
                gap_mean=float(np.sum(ww * gg)),
                p_positive=float(np.sum(ww * (gg > 0))))


def posterior_params(theta: dict, w: np.ndarray) -> dict:
    """每个参数的先验 vs 后验中位与 90% 区间，并给出"被数据收紧了多少"。"""
    out = {}
    for k, v in theta.items():
        v = np.asarray(v, float)
        if v.ndim == 0 or v.size != w.size:
            continue
        pri = [float(np.quantile(v, q)) for q in (0.05, 0.5, 0.95)]
        pos = wquantile(v, w, [0.05, 0.5, 0.95])
        wid_pri = pri[2] - pri[0]
        wid_pos = pos[2] - pos[0]
        out[k] = dict(prior=pri, posterior=pos,
                      shrink=float(1.0 - wid_pos / wid_pri) if wid_pri > 0 else 0.0,
                      shift_in_prior_sd=float(
                          (pos[1] - pri[1]) / max(np.std(v), 1e-12)))
    return out


# ----------------------------------------------------------- 决策 ----


def decision_change(p_prior: float, p_post: float, cost_keep: float,
                    cost_missed: float) -> dict:
    """标定前后，最优动作变了没有。这才是标定值不值得做的判据。"""
    p_star = cost_keep / cost_missed
    act = lambda p: "保留该组" if p > p_star else "不保留"
    loss = lambda p, a: (cost_keep if a == "保留该组"
                         else p * cost_missed)
    a0, a1 = act(p_prior), act(p_post)
    return dict(p_star=p_star, p_prior=p_prior, p_posterior=p_post,
                action_prior=a0, action_posterior=a1,
                changed=bool(a0 != a1),
                loss_prior=float(loss(p_post, a0)),
                loss_posterior=float(loss(p_post, a1)),
                groups_saved=float(loss(p_post, a0) - loss(p_post, a1)))


# ------------------------------------------------------- CSV 输入 ----


REQUIRED = ("demo", "quantity", "value")


def read_measurements(path) -> list:
    """读实验数据表。一行一个测量。

    列：
      demo       D1 … D14
      quantity   可观测量的名字（见各 demo 的 OBSERVABLES，或直接写参数名）
      value      测到的值（binomial 时写事件数 k）
      n          binomial 时的总数；其余留空
      kind       normal / lognormal / binomial，留空默认 lognormal
      sd         kind=normal 时的标准差
      gsd        kind=lognormal 时的几何标准差（1.3 ≈ ±30%）
      note       自由文本，原样带进结果
    """
    rows = []
    with open(path, newline="", encoding="utf-8-sig") as f:
        for i, r in enumerate(csv.DictReader(f), 2):
            r = {(k or "").strip(): (v or "").strip() for k, v in r.items()}
            if not r.get("demo") or r["demo"].startswith("#"):
                continue
            miss = [c for c in REQUIRED if not r.get(c)]
            if miss:
                raise ValueError(f"第 {i} 行缺少列 {miss}")
            kind = (r.get("kind") or "lognormal").lower()
            o = dict(demo=r["demo"].upper(), quantity=r["quantity"],
                     kind=kind, note=r.get("note", ""), line=i)
            if kind == "binomial":
                o["k"] = float(r["value"]); o["n"] = float(r["n"])
                o["value"] = o["k"] / max(o["n"], 1e-9)
            else:
                o["value"] = float(r["value"])
                if kind == "normal":
                    o["sd"] = float(r["sd"]) if r.get("sd") else abs(o["value"]) * 0.2
                else:
                    o["gsd"] = float(r["gsd"]) if r.get("gsd") else 1.3
            rows.append(o)
    return rows


def write_template(path, entries: list) -> None:
    """生成一张待填的数据表。"""
    cols = ["demo", "quantity", "value", "n", "kind", "sd", "gsd",
            "unit", "assay", "why", "note"]
    with open(path, "w", newline="", encoding="utf-8-sig") as f:
        wr = csv.DictWriter(f, fieldnames=cols)
        wr.writeheader()
        for e in entries:
            wr.writerow({c: e.get(c, "") for c in cols})


# ============================================================================
# 退火 SMC：重要性重加权在高维下会塌掉，这是补救
# ============================================================================
# 恢复检验第一次跑出 ESS = 2/3000。每一条观测单独看都"相容"（尾概率 0.24–0.98），
# 所以不是模型错了 —— 是 8 条约束在 23 维里同时成立的先验样本，3000 个里一个都
# 没有。这是维数灾难，不是模型问题，而朴素重加权没有办法。
#
# 正确的工具是带 MCMC 移动步的退火序贯蒙特卡洛：
#   目标序列  pi_phi(theta) ∝ prior(theta) · L(theta)^phi,  phi: 0 → 1
#   每一步    自适应选 phi 使 ESS 不低于阈值 → 重采样 → 在无约束空间做
#            随机游走 Metropolis（目标就是 pi_phi，所以是精确的）
# 粒子因此能"走到"数据所在的那块区域，而不是指望先验正好抽中。

from scipy.stats import norm as _norm                     # noqa: E402


def _to_u(spec: dict, x: np.ndarray) -> np.ndarray:
    """参数 → 无约束空间。每个分布用自己的自然变换。"""
    x = np.asarray(x, float)
    d = spec["dist"]
    if d == "lognorm":
        return np.log(np.maximum(x, 1e-300))
    if d == "logitnorm":
        p = np.clip(x, 1e-12, 1 - 1e-12)
        return np.log(p / (1 - p))
    if d == "uniform":
        s = np.clip((x - spec["lo"]) / (spec["hi"] - spec["lo"]), 1e-12, 1 - 1e-12)
        return np.log(s / (1 - s))
    if d == "norm":
        return x
    raise ValueError(d)


def _from_u(spec: dict, u: np.ndarray) -> np.ndarray:
    u = np.asarray(u, float)
    d = spec["dist"]
    if d == "lognorm":
        return np.exp(np.clip(u, -700, 700))
    if d == "logitnorm":
        return 1.0 / (1.0 + np.exp(-np.clip(u, -700, 700)))
    if d == "uniform":
        s = 1.0 / (1.0 + np.exp(-np.clip(u, -700, 700)))
        return spec["lo"] + s * (spec["hi"] - spec["lo"])
    if d == "norm":
        return u
    raise ValueError(d)


def _logprior_u(spec: dict, u: np.ndarray) -> np.ndarray:
    """无约束空间里的先验对数密度（含雅可比）。"""
    u = np.asarray(u, float)
    d = spec["dist"]
    if d == "lognorm":
        return _norm.logpdf(u, np.log(spec["median"]), np.log(spec["gsd"]))
    if d == "logitnorm":
        m = spec["median"]
        return _norm.logpdf(u, np.log(m / (1 - m)), np.log(spec["gsd"]))
    if d == "uniform":
        # p(u) = s(1-s)；lo/hi 的常数因子与 u 无关，省去
        a = -np.abs(u)
        return a - 2.0 * np.log1p(np.exp(a))
    if d == "norm":
        return _norm.logpdf(u, spec["mean"], spec["sd"])
    raise ValueError(d)


def _loglik_of(obs: list, preds: dict) -> np.ndarray:
    n = len(next(iter(preds.values())))
    ll = np.zeros(n)
    for o in obs:
        q = o["quantity"]
        if q not in preds:
            continue
        pred = np.asarray(preds[q], float)
        kind = o.get("kind", "lognormal")
        if kind == "binomial":
            li = _loglik_binomial(pred, o["k"], o["n"])
        elif kind == "normal":
            li = _loglik_normal(pred, o["value"], o["sd"])
        else:
            li = _loglik_lognormal(pred, o["value"], o["gsd"])
        ll = ll + np.where(np.isfinite(li), li, -np.inf)
    return ll


def _ess_at(ll: np.ndarray, dphi: float) -> float:
    a = dphi * ll
    ok = np.isfinite(a)
    if not ok.any():
        return 0.0
    w = np.exp(a[ok] - a[ok].max())
    s = w.sum()
    return float(s * s / np.sum(w * w)) if s > 0 else 0.0


def smc(priors: dict, predict_fn, obs: list, n: int = 1500,
        ess_target: float = 0.5, n_move: int = 3, seed: int = 0,
        max_stages: int = 40, verbose: bool = True) -> dict:
    """退火 SMC。

    predict_fn(theta_dict) -> {quantity: array}，theta_dict 的每个值是长 n 的数组。
    返回等权粒子（已重采样），可以当作后验样本直接用。
    """
    rng = np.random.default_rng(seed)
    keys = list(priors.keys())
    U = np.column_stack([
        _to_u(priors[k], quantile_to_value(priors[k], rng.random(n)))
        for k in keys])

    theta = lambda U_: {k: _from_u(priors[k], U_[:, j]) for j, k in enumerate(keys)}
    logprior = lambda U_: np.sum(
        [_logprior_u(priors[k], U_[:, j]) for j, k in enumerate(keys)], axis=0)

    preds = predict_fn(theta(U))
    ll = _loglik_of(obs, preds)
    phi, stages, n_eval = 0.0, [], n
    scale = 0.5

    while phi < 1.0 and len(stages) < max_stages:
        lo, hi = 0.0, 1.0 - phi
        for _ in range(60):                      # 二分选步长，保住 ESS
            mid = 0.5 * (lo + hi)
            if _ess_at(ll, mid) >= ess_target * n:
                lo = mid
            else:
                hi = mid
        dphi = max(lo, 1e-4)
        a = dphi * ll
        a = np.where(np.isfinite(a), a, -np.inf)
        w = np.exp(a - np.nanmax(a[np.isfinite(a)]))
        w = np.where(np.isfinite(w), w, 0.0)
        if w.sum() <= 0:
            return dict(ok=False, reason="SMC：某一阶段权重全为 0", phi=phi)
        w /= w.sum()
        ess = float(1.0 / np.sum(w ** 2))
        phi += dphi

        idx = rng.choice(n, size=n, p=w)         # 系统重采样
        U, ll = U[idx], ll[idx]

        cov = np.cov(U.T) + 1e-10 * np.eye(len(keys))
        L = np.linalg.cholesky(cov)
        lp = logprior(U)
        acc_tot = 0.0
        for _ in range(n_move):                  # Metropolis 移动（目标即 pi_phi）
            Up = U + scale * (rng.normal(size=U.shape) @ L.T)
            tp = theta(Up)
            pp = predict_fn(tp)
            n_eval += n
            llp = _loglik_of(obs, pp)
            lpp = logprior(Up)
            logr = (lpp + phi * llp) - (lp + phi * ll)
            acc = np.log(rng.random(n)) < np.where(np.isfinite(logr), logr, -np.inf)
            U[acc], ll[acc], lp[acc] = Up[acc], llp[acc], lpp[acc]
            acc_tot += float(acc.mean())
        rate = acc_tot / n_move
        scale *= float(np.exp(2.0 * (rate - 0.234)))   # 自适应步长
        scale = float(np.clip(scale, 1e-3, 5.0))
        stages.append(dict(phi=float(phi), dphi=float(dphi), ess=ess,
                           accept=rate, scale=scale))
        if verbose:
            print(f"   SMC φ={phi:.4f} (+{dphi:.4f})  ESS={ess:.0f}  "
                  f"接受率={rate:.2f}  步长={scale:.3f}")

    th = theta(U)
    return dict(ok=True, theta=th, U=U, loglik=ll, stages=stages,
                n_particles=n, n_model_evals=n_eval,
                n_stages=len(stages), phi_final=float(phi),
                unique_fraction=float(len(np.unique(U[:, 0])) / n))


from .params import quantile_to_value                     # noqa: E402,F401
