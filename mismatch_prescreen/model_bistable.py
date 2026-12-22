"""Demo 9：REF52 / 血清 / Rb–E2F 开关（机制 03 + 19）。

原表第 03 行把实验设计写得很具体，这里逐条对上：

  何时失配："刺激处于细胞周期承诺点附近时，**起始状态或刺激历史不同**可造成开关式应答。"
  预筛方法："用 E2F 单细胞分布和刺激历史校准 ODE，**分别扫描增强和减弱刺激的情景**。"
  失效信号："**相同终点刺激下，两种历史产生不同 E2F 阳性比例或双峰分布**。"
  首轮保留："保留阈值两侧及**两种历史汇合到同一终点**的条件。"
  可以暂缓："两端平台区各留代表点，**采样集中在预测跳变区**。"
  功能验证："测 E2F 分布及进入 S 期的比例。**无历史依赖时下调双稳态解释**。"

换的数学是**分岔分析**。但更要紧的是，这一条的失配是**另一种类型**：

  前八条的失配都是"参数不同 ⇒ 数值有落差"。
  这一条是"参数**完全相同**、当前刺激**完全相同**，结果仍然不同" ——
  因为系统有两个稳态，落在哪个上取决于**走过来的路**。

所以它不能靠"把本底测准"来消除。再精确地测当前状态也没用，
**必须记录刺激历史**。这是一条测什么都救不了、只能改实验设计的失配。

模型（Rb–E2F 正反馈，两变量）：

    dE/dt = k_m·S/(K_m+S) + k_e·E²/(K_e²+E²)·K_r/(K_r+R) − d_e·E
    dR/dt = k_r − k_p·E·R/(K_p+R) − d_r·R

E 是 E2F 活性，R 是去磷酸化（有活性）的 Rb。E2F 经 CycE/CDK2 把 Rb 磷酸化掉，
Rb 少了又放出更多 E2F —— 这就是正反馈。

------------------------------------------------------------------------------
为什么这一条可以**全部算成闭式**，不用打靶
------------------------------------------------------------------------------

第二式在给定 E 时对 R 是一元二次，有闭式正根 R(E)。代回第一式，整个系统塌成

    g(E; S) = A(S) + f(E) − d_e·E = 0,   A(S) = k_m·S/(K_m+S)

血清**只进入 A**，不进入 f。于是鞍结分岔条件

    g = 0  且  ∂g/∂E = 0  ⟹  f'(E) = d_e

**与 S 无关**：两个折点的 E 只要解一个一元方程就有，再回代 A = d_e·E − f(E)
就直接得到对应的血清水平。两次求根拿到整条滞后回线，不用对 S 做嵌套二分。

记 φ(E) = d_e·E − f(E)（"需求曲线"）。f 是 S 型的，所以 φ 先升、在 E_a 处取极大、
再降、在 E_b 处取极小、再升。稳态就是 φ(E) = A 的解：

    A < φ(E_b)            → 唯一低态
    φ(E_b) < A < φ(E_a)   → 双稳（中间那个是分界点）
    A > φ(E_a)            → 唯一高态

所以 **S_on ↔ A = φ(E_a)**（低态消失，开关跳上去），
**S_off ↔ A = φ(E_b)**（高态消失，开关掉下来），而 φ(E_a) > φ(E_b) ⟹ S_on > S_off。
"""

from __future__ import annotations

from math import erfc, sqrt

import numpy as np
from scipy.optimize import brentq


# ---------------------------------------------------------------------------
# 闭式消元
# ---------------------------------------------------------------------------


def rb_at(p: dict, E):
    """给定 E2F 活性，Rb 的稳态（一元二次的正根，闭式）。

        d_r·R² + (d_r·K_p + k_p·E − k_r)·R − k_r·K_p = 0

    常数项 −k_r·K_p < 0，判别式恒正、恒有唯一正根 —— 不会无解。
    """
    E = np.asarray(E, float)
    b = p["d_r"] * p["K_p"] + p["k_p"] * E - p["k_r"]
    c = -p["k_r"] * p["K_p"]
    disc = b * b - 4.0 * p["d_r"] * c
    return (-b + np.sqrt(np.maximum(disc, 0.0))) / (2.0 * p["d_r"])


def feedback(p: dict, E):
    """正反馈项 f(E)：E2F 自激活，被 Rb 压制。与血清无关。"""
    E = np.asarray(E, float)
    R = rb_at(p, E)
    return p["k_e"] * E ** 2 / (p["K_e"] ** 2 + E ** 2) * p["K_r"] / (p["K_r"] + R)


def demand(p: dict, E):
    """φ(E) = d_e·E − f(E)。稳态即 φ(E) = A(S)。"""
    return p["d_e"] * np.asarray(E, float) - feedback(p, E)


def A_of_S(p: dict, S):
    """血清输入项 A(S) = k_m·S/(K_m+S)。上界是 k_m —— 这个上界很要紧。"""
    S = np.asarray(S, float)
    return p["k_m"] * S / (p["K_m"] + S)


def S_of_A(p: dict, A: float) -> float:
    """A 反解回血清。A ≥ k_m 时无解（血清再高也到不了）⇒ 返回 inf。"""
    if A >= p["k_m"]:
        return float("inf")
    if A <= 0:
        return 0.0
    return float(p["K_m"] * A / (p["k_m"] - A))


# ---------------------------------------------------------------------------
# 稳态与分岔
# ---------------------------------------------------------------------------


def E_ceiling(p: dict) -> float:
    """E 的解析上界。

    f(E) ≤ k_e 且 A(S) ≤ k_m，所以任何稳态都满足 d_e·E ≤ k_m + k_e，
    即 E ≤ (k_m+k_e)/d_e。扫描网格必须覆盖到这里 —— 固定的 E_max=20
    在 k_e 很大时会把高态整个漏在网格外，于是"反馈极强的细胞"被误判成无稳态。
    """
    return float(1.2 * (p["k_m"] + p["k_e"]) / p["d_e"] + 1.0)


def _grid(p: dict, n: int, E_max: float | None = None) -> np.ndarray:
    """几何间距的扫描网格：低 E 的精细结构和高 E 的平台同时能分辨。"""
    hi = E_ceiling(p) if E_max is None else float(E_max)
    return np.geomspace(1e-7, hi, n)


def steady_states(p: dict, S: float, E_max: float | None = None,
                  n_scan: int = 800) -> dict:
    """给定血清水平下的**全部**稳态，并判稳定性。

    中间那个不稳定解（分界点）必须找到 —— 它就是"历史决定命运"的分水岭。
    """
    A = float(A_of_S(p, S))
    grid = _grid(p, n_scan, E_max)
    f = A - demand(p, grid)          # = g(E; S)
    roots = []
    for i in range(n_scan - 1):
        if f[i] == 0.0:
            roots.append(float(grid[i]))
        elif f[i] * f[i + 1] < 0:
            roots.append(float(brentq(lambda x: A - float(demand(p, x)),
                                      grid[i], grid[i + 1], xtol=1e-13)))
    roots = sorted(set(round(r, 10) for r in roots))
    stab = []
    for r in roots:
        h = max(1e-7, 1e-5 * max(r, 1e-3))
        d = (float(demand(p, r + h)) - float(demand(p, r - h))) / (2 * h)
        stab.append(bool(d > 0))     # dφ/dE > 0 ⇔ dg/dE < 0 ⇒ 稳定
    return dict(E=roots, stable=stab, n_stable=int(sum(stab)),
                low=float(roots[0]) if roots else float("nan"),
                high=float(roots[-1]) if roots else float("nan"),
                separatrix=float(roots[1]) if len(roots) == 3 else float("nan"),
                bistable=bool(sum(stab) >= 2))


def folds(p: dict, E_max: float | None = None, n_scan: int = 1200) -> dict:
    """鞍结分岔点：解 f'(E) = d_e，再回代拿血清阈值。

    返回 S_on（低态消失、开关跳上去）与 S_off（高态消失、开关掉下来）。
    两者之间就是"同一个刺激、两种答案"的滞后窗口。

    `reachable` 为假表示 φ(E_a) ≥ k_m：血清输入有饱和上界，
    **再多血清也打不开这个开关**。这不是数值毛病，是模型的真实结论。
    """
    grid = _grid(p, n_scan, E_max)
    phi = demand(p, grid)
    dphi = np.gradient(phi, grid)
    sc = [i for i in range(n_scan - 1) if dphi[i] * dphi[i + 1] < 0]
    none = dict(bistable_any=False, S_on=None, S_off=None, width_fold=None,
                E_a=None, E_b=None, reachable=False)
    if len(sc) < 2:
        return none

    def _dphi(x):
        h = max(1e-7, 1e-5 * max(x, 1e-3))
        return (float(demand(p, x + h)) - float(demand(p, x - h))) / (2 * h)

    try:
        E_a = float(brentq(_dphi, grid[sc[0]], grid[sc[0] + 1], xtol=1e-12))
        E_b = float(brentq(_dphi, grid[sc[-1]], grid[sc[-1] + 1], xtol=1e-12))
    except ValueError:
        return none
    A_on, A_off = float(demand(p, E_a)), float(demand(p, E_b))
    if A_on <= A_off:                      # 两个折点重合，实际不双稳
        return none
    S_on, S_off = S_of_A(p, A_on), S_of_A(p, A_off)
    width = (float(S_on / S_off) if np.isfinite(S_on) and S_off > 0
             else float("inf"))
    return dict(bistable_any=True, S_on=S_on, S_off=S_off, width_fold=width,
                E_a=E_a, E_b=E_b, A_on=A_on, A_off=A_off,
                reachable=bool(np.isfinite(S_on)))


# ---------------------------------------------------------------------------
# 历史：准静态规则（精确），以及有限速率下它什么时候不成立
# ---------------------------------------------------------------------------


def gate_absolute(p: dict) -> float:
    """与血清水平**无关**的"E2F 阳性"门限：两个折点的几何平均。

    为什么不用"该血清下的分界点"：系统单稳时低态与高态是同一个数，
    `0.5·(low+high)` 就等于状态本身，于是 `E > gate` 恒为假 —— 单稳的高态会被
    误判成低态。折点的几何平均落在不稳定中支附近，而且整条滞后回线共用一个值，
    所以两种历史、各种血清下的判定是可比的。
    """
    fd = folds(p)
    if fd["bistable_any"]:
        return float(np.sqrt(fd["E_a"] * fd["E_b"]))
    # 不双稳时没有折点，退回到名义血清下稳态的一半
    return float(0.5 * steady_states(p, p.get("S_nominal", 1.0))["high"])


def branch_quasistatic(p: dict, S_final: float, direction: str) -> str:
    """血清**足够慢**地调到 S_final 时，细胞停在哪个分支上。

    这是分岔结构的直接推论，不需要积分：
      升上来：一路待在低态，直到 S > S_on 才跳上去
      降下去：一路待在高态，直到 S < S_off 才掉下来

    数值上验证过：**坡度从 0（阶跃）到 600 h，结论完全一样。**
    阶跃不会冲过分岔点 —— 起点就在低吸引域深处，而刺激此后不变，
    所以轨迹没有机会越过分界点。这条负面结果正是闭式蒙特卡洛的依据：
    既然任何单调路径都给同一个答案，就不必逐个细胞积分 ODE。
    """
    fd = folds(p)
    if not fd["bistable_any"]:
        ss = steady_states(p, S_final)
        return "high" if ss["high"] > gate_absolute(p) else "low"
    if direction == "up":
        return "high" if (np.isfinite(fd["S_on"])
                          and S_final >= fd["S_on"]) else "low"
    return "high" if S_final >= fd["S_off"] else "low"


def integrate(p: dict, E0: float, R0: float, S_of_t, T: float,
              dt: float = 0.02) -> dict:
    """显式积分两变量 ODE（刺激可以随时间变）—— 用来验证准静态规则，
    以及回答"多慢才算慢"。"""
    n = int(T / dt)
    E, R = float(E0), float(R0)
    for i in range(n):
        S = float(S_of_t(i * dt))
        A = float(A_of_S(p, S))
        fb = (p["k_e"] * E ** 2 / (p["K_e"] ** 2 + E ** 2)
              * p["K_r"] / (p["K_r"] + R))
        dE = A + fb - p["d_e"] * E
        dR = p["k_r"] - p["k_p"] * E * R / (p["K_p"] + R) - p["d_r"] * R
        E = max(E + dE * dt, 0.0)
        R = max(R + dR * dt, 0.0)
    return dict(E=float(E), R=float(R))


def ramp_branch(p: dict, S_final: float, direction: str, ramp_h: float,
                S_lo: float = 0.02, S_hi: float = 40.0, dt: float = 0.02,
                hold_h: float = 300.0, gate: float | None = None) -> dict:
    """以**有限速率**把血清调到 S_final，再保持，看最后落在哪个分支。

    ramp_h 很大 ⇒ 准静态；很小 ⇒ 接近阶跃。阶跃会**冲过**分岔点：
    从低血清一步跳进窗口，细胞来不及沿低分支走，可能直接冲上高态 ——
    于是"历史"的效果被洗掉。这给实验一个具体要求：
    **换液要慢，或者至少把换液速度记下来。**
    """
    S0 = S_lo if direction == "up" else S_hi
    ss0 = steady_states(p, S0)
    E0 = ss0["low"] if direction == "up" else ss0["high"]
    R0 = float(rb_at(p, E0))

    def S_t(t):
        if t >= ramp_h:
            return S_final
        return float(S0 * (S_final / S0) ** (t / max(ramp_h, 1e-12)))

    out = integrate(p, E0, R0, S_t, ramp_h + hold_h, dt)
    # 门限必须由**群体的名义参数**定一次后传进来。比较不同 k_e 的细胞时
    # 各算各的门限是错的：gate_absolute 对不双稳的细胞会退化成 0.5·E_ss，
    # 而 E_ss > 0.5·E_ss 恒成立 ⇒ 反馈极弱的细胞也会被判成阳性。
    if gate is None:
        gate = gate_absolute(p)
    out["branch"] = "high" if out["E"] > gate else "low"
    out["gate"] = float(gate)
    return out


def spike_flip_duration(p: dict, S_spike: float, S_base: float,
                        d_lo: float = 0.02, d_hi: float = 72.0,
                        dt: float = 0.01, settle_h: float = 500.0) -> dict:
    """一次**短暂**的高血清冲击，要多久才会把开关永久性地翻上去。

    这才是这条机制在实操里真正的风险，而且方向和直觉相反：

      - 把血清**慢慢**调进滞后窗口：历史完全有效，低态的细胞老实待在低态；
        坡度从阶跃到 600 h 都一样（见 branch_quasistatic）。
      - 但只要**短暂越过 S_on 再退回窗口内**，细胞就翻上去并**永久留在高分支**。
        换液、消化传代、运输途中的一次血清尖峰就够。

    所以"刺激历史"不是一句定性的话：它有一个可以查的时间常数。
    返回 None 表示在 d_hi 之内翻不过去。
    """
    ss = steady_states(p, S_base)
    gate = gate_absolute(p)
    E0, R0 = ss["low"], float(rb_at(p, ss["low"]))

    def flips(dur: float) -> bool:
        r = integrate(p, E0, R0,
                      lambda t: (S_spike if t < dur else S_base),
                      dur + settle_h, dt)
        return bool(r["E"] > gate)

    if not flips(d_hi):
        return dict(duration_h=None, flips_within=False, gate=float(gate))
    if flips(d_lo):
        return dict(duration_h=float(d_lo), flips_within=True, gate=float(gate))
    a, b = d_lo, d_hi
    for _ in range(26):
        m = 0.5 * (a + b)
        if flips(m):
            b = m
        else:
            a = m
    return dict(duration_h=float(0.5 * (a + b)), flips_within=True,
                gate=float(gate))


# ---------------------------------------------------------------------------
# 单细胞：E2F 阳性比例（闭式尾概率，不逐个细胞积分）
# ---------------------------------------------------------------------------


def _is_positive(p: dict, k_e: float, S_final: float, direction: str,
                 gate: float) -> bool:
    """一个反馈强度为 k_e 的细胞，在这个终点血清和这种历史下，是不是 E2F 阳性。

    `gate` 必须由**群体的名义参数**算一次后传进来，不能每个细胞各算一个：
    流式上的阳性门是整块板共用的一条线，而且 gate_absolute 对不双稳的参数组
    会退化（0.5·E 永远在 E 之下，于是所有细胞都被判成阳性）。
    """
    q = dict(p)
    q["k_e"] = float(k_e)
    fd = folds(q, n_scan=500)
    if not fd["bistable_any"]:
        # 单稳：没有分支可言，直接看唯一的稳态落在门限哪一侧
        return bool(steady_states(q, S_final)["high"] > gate)
    if direction == "up":
        return bool(np.isfinite(fd["S_on"]) and S_final >= fd["S_on"])
    return bool(S_final >= fd["S_off"])


def _critical_ke(p: dict, S_final: float, direction: str, gate: float,
                 lo: float = 1e-3, hi: float = 1e4) -> float:
    """让细胞刚好变成阳性的反馈强度 k_e。

    反馈越强开关越容易开（S_on、S_off 都随 k_e 下降），所以"阳性"在 k_e 上是单调的，
    阈值唯一。于是阳性比例 = 对数正态的尾概率，**不用逐个细胞积分 ODE**。
    对布尔判定直接二分，比对一个连续量求根更稳 —— 不双稳的那一段本来就没有
    连续的"S_on"可言。返回 0 表示全阳，inf 表示全阴。
    """
    if _is_positive(p, lo, S_final, direction, gate):
        return 0.0                      # 连最弱的反馈都阳性 ⇒ 全阳
    if not _is_positive(p, hi, S_final, direction, gate):
        return float("inf")             # 连最强的反馈都阴性 ⇒ 全阴
    a, b = np.log(lo), np.log(hi)
    for _ in range(40):
        m = 0.5 * (a + b)
        if _is_positive(p, float(np.exp(m)), S_final, direction, gate):
            b = m
        else:
            a = m
    return float(np.exp(0.5 * (a + b)))


def e2f_positive(p: dict, S_final: float, direction: str,
                 gate: float | None = None) -> float:
    """一群细胞在同一终点血清、同一种历史下，E2F 阳性（落在高分支）的比例。

    细胞间差异放在正反馈强度 k_e 上（最常见的来源：CycE/CDK2 与 Rb 表达量的差异）。
    """
    if gate is None:
        gate = gate_absolute(p)
    k_crit = _critical_ke(p, S_final, direction, gate)
    if k_crit <= 0.0:
        return 1.0
    if not np.isfinite(k_crit):
        return 0.0
    sig = np.log(max(1.0 + p["cv_ke"], 1.000001))
    z = (np.log(k_crit) - np.log(p["k_e"])) / sig   # k_e 对数正态，中位数 k_e
    return float(0.5 * erfc(z / sqrt(2.0)))


def history_gap(theta: dict, S_final: float | None = None,
                where: str = "midpoint") -> dict:
    """批量：同一终点刺激下，两种历史的 E2F 阳性比例差（百分点）。

    **两个情境的参数完全一样**，差的只有走过来的路。

    where 决定在哪个血清浓度上问这个问题，两种问法答的是不同的事：

      "midpoint"：停在该样本自己的滞后窗口几何中点。
                  答的是"**这个机制在这个本底下有没有能力咬人**"。
      "nominal"： 停在实验者自己选的 S_nominal。
                  答的是"**我这个实验、我选的血清浓度，会不会撞上它**"。

    两者之差就是"采样点选在哪"的全部代价：机制有能力咬人，
    但你挑的浓度在窗口外，就什么也看不到 —— 而且看不到不等于不存在。
    """
    m = max(int(np.size(v)) for v in theta.values())
    up, dn, s_on, s_off, sf = (np.full(m, np.nan) for _ in range(5))
    bist, reach = np.zeros(m, bool), np.zeros(m, bool)
    for j in range(m):
        p = {k: float(np.atleast_1d(v)[j if np.size(v) > 1 else 0])
             for k, v in theta.items()}
        fd = folds(p, n_scan=500)
        bist[j] = fd["bistable_any"]
        reach[j] = bool(fd.get("reachable"))
        if fd["bistable_any"]:
            s_on[j] = fd["S_on"]
            s_off[j] = fd["S_off"]
        if S_final is not None:
            Sf = float(S_final)
        elif where == "nominal":
            Sf = float(p.get("S_nominal", 1.0))
        else:
            Sf = (float(np.sqrt(fd["S_on"] * fd["S_off"]))
                  if fd["bistable_any"] and np.isfinite(fd["S_on"])
                  else float(p.get("S_nominal", 1.0)))
        sf[j] = Sf
        g = gate_absolute(p)
        up[j] = e2f_positive(p, Sf, "up", g)
        dn[j] = e2f_positive(p, Sf, "down", g)
    return dict(frac_up=up, frac_down=dn, gap_pp=(dn - up) * 100.0,
                S_on=s_on, S_off=s_off, S_final=sf,
                width_fold=s_on / np.maximum(s_off, 1e-12),
                bistable=bist, reachable=reach)


def gap_only(theta: dict, where: str = "nominal") -> np.ndarray:
    """默认按**实验者选的血清浓度**算 —— 这才是"我这个实验会不会撞上它"。"""
    return history_gap(theta, where=where)["gap_pp"]


# ---------------------------------------------------------------------------
# 机制 19：按目标组织的周期组成重加权
# ---------------------------------------------------------------------------


def reweight_by_cycle(p: dict, frac_cycling_cellline: float,
                      frac_cycling_tissue: float, S_final: float) -> dict:
    """原表第 19 行要的"按目标组织的周期比例重加权药物响应"。

    细胞系里几乎所有细胞都在周期里（已越过限制点 ⇒ 在高分支），
    组织里只有一小部分在增殖。把这两个比例当作"原本落在高分支的份额"，
    再各自按历史推演 —— 同一条药效曲线，两个群体平均。

    这把机制 03（开关）与机制 19（周期组成）接到了一起：
    **周期组成决定有多少细胞走的是"降下去"那条路。**
    """
    g = gate_absolute(p)
    hi = e2f_positive(p, S_final, "down", g)  # 原本在增殖的那部分走"降"路
    lo = e2f_positive(p, S_final, "up", g)    # 原本静息的那部分走"升"路
    cell = frac_cycling_cellline * hi + (1 - frac_cycling_cellline) * lo
    tis = frac_cycling_tissue * hi + (1 - frac_cycling_tissue) * lo
    return dict(frac_positive_cellline=float(cell),
                frac_positive_tissue=float(tis),
                gap_pp=float((cell - tis) * 100.0),
                branch_high=float(hi), branch_low=float(lo))
