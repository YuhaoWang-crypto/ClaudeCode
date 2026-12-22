"""Demo 7：HCT116 肿瘤球 / 多柔比星 / 空间梯度（机制 17 + 08 + 15）。

原表第 17 行写得很准："表层细胞响应强，核心可能因供氧、酸度或药物渗透不足而残存。
**整球平均会掩盖差异**。"

这一条换的数学是**反应扩散偏微分方程**（球对称，稳态）。前六条都是常微分或代数，
这是第一条有空间维度的。

要害在于：核心细胞活下来有**两个完全不同的原因**，而它们的补救措施相反 ——

  (A) **药进不去**（渗透）—— 多柔比星与 DNA 结合极强，边扩散边被吃掉，
      穿透深度由 Thiele 模数 φ = R·sqrt(k/D) 决定。补救：改递送。
  (B) **那里的细胞不分裂**（低氧静息，机制 08）—— 多柔比星是 S 期依赖的，
      不增殖的细胞本来就难杀。补救：换药物类别。改递送一点用都没有。

所以"核心残存"这一个观察，对应两种完全不同的下一步。本模型把两者拆开。

第三条机制 15（接触与密度）从耗氧密度 rho 进入：致密组织的单位体积耗氧
远高于稀疏培养，这同时加深低氧和加剧药物消耗。

方程（r 为半径，R 为球半径）：

    氧：  D_O ∇²C_O = rho · V_O · C_O/(K_O + C_O)        （米氏消耗，会耗尽）
    药：  D_d ∇²C_d = rho · k_bind · C_d                  （一级结合/截留）
    酸：  pH(r) 随氧亏缺下降；多柔比星是弱碱，胞外酸化降低中性分数，
          于是**可进入细胞的游离药**进一步减少（机制 17 点名的"局部酸度"）

    净生长： dlnN/dt = g(r) − d(r)
             g(r) = g_max · C_O/(K_g + C_O)               低氧放慢增殖
             d(r) = d_base + k_kill · C_free(r) · (g/g_max)^m_cyc
                                                           S 期依赖的杀伤

单层情境 = 同一个模型取 R → 0：所有细胞都看到表面的氧、pH 和药。
这正是"二维培养 vs 组织"的对照，而且两边用的是同一套参数。
"""

from __future__ import annotations

import numpy as np

# ---------------------------------------------------------------------------
# 球坐标有限差分。r = 0 处的奇点用对称条件处理：
#   ∇²C = C'' + (2/r)C'，而 r→0 时 (2/r)C' → 2C''，所以中心格点的系数是 3C''。
# ---------------------------------------------------------------------------


def _laplacian_matrix(n: int, dr: float):
    """球对称拉普拉斯算子的三对角系数（节点 r_i = i·dr, i = 0..n-1）。"""
    lo = np.zeros(n)
    di = np.zeros(n)
    up = np.zeros(n)
    # 中心：∇²C ≈ 6 (C_1 − C_0) / dr²
    di[0] = -6.0 / dr**2
    up[0] = 6.0 / dr**2
    for i in range(1, n - 1):
        r = i * dr
        lo[i] = (1.0 - dr / r) / dr**2
        di[i] = -2.0 / dr**2
        up[i] = (1.0 + dr / r) / dr**2
    # 最外节点由边界条件覆盖
    di[-1] = 1.0
    return lo, di, up


def _thomas(lo, di, up, b):
    """三对角求解（Thomas 算法）。"""
    n = b.size
    c = np.zeros(n)
    d = np.zeros(n)
    c[0] = up[0] / di[0]
    d[0] = b[0] / di[0]
    for i in range(1, n):
        m = di[i] - lo[i] * c[i - 1]
        c[i] = up[i] / m if i < n - 1 else 0.0
        d[i] = (b[i] - lo[i] * d[i - 1]) / m
    x = np.zeros(n)
    x[-1] = d[-1]
    for i in range(n - 2, -1, -1):
        x[i] = d[i] - c[i] * x[i + 1]
    return x


def solve_oxygen(p: dict, R_um: float, n: int = 161) -> np.ndarray:
    """米氏耗氧下的稳态氧分布。牛顿迭代，氧耗尽处夹到 0。"""
    if R_um <= 1e-9:
        return np.full(n, p["O2_surface"])
    dr = R_um / (n - 1)
    lo, di, up = _laplacian_matrix(n, dr)
    D = p["D_O2"]
    V = p["rho_cell"] * p["V_O2"]
    K = p["K_O2"]
    C = np.full(n, p["O2_surface"])
    for _ in range(80):
        # 消耗项及其导数（对 C）
        f = V * C / (K + C)
        df = V * K / (K + C) ** 2
        # D∇²C − f(C) = 0  →  牛顿：D∇²δ − df·δ = f − D∇²C
        a_lo, a_di, a_up = D * lo, D * di - df, D * up
        lap = np.zeros(n)
        lap[0] = D * (di[0] * C[0] + up[0] * C[1])
        lap[1:-1] = D * (lo[1:-1] * C[:-2] + di[1:-1] * C[1:-1] + up[1:-1] * C[2:])
        rhs = f - lap
        rhs[-1] = 0.0
        a_di[-1], a_lo[-1], a_up[-1] = 1.0, 0.0, 0.0
        delta = _thomas(a_lo, a_di, a_up, rhs)
        C = np.maximum(C + delta, 0.0)
        C[-1] = p["O2_surface"]
        if np.max(np.abs(delta)) < 1e-10 * max(p["O2_surface"], 1e-12):
            break
    return C


def solve_drug(p: dict, R_um: float, n: int = 161) -> np.ndarray:
    """一级结合下的稳态药物分布。线性，一次求解即可。

    线性正是好事：它有闭式解，可以用来核对数值解（见 analytic_linear）。
    """
    if R_um <= 1e-9:
        return np.full(n, p["drug_surface"])
    dr = R_um / (n - 1)
    lo, di, up = _laplacian_matrix(n, dr)
    D = p["D_drug"]
    k = p["rho_cell"] * p["k_bind"]
    a_lo, a_di, a_up = D * lo, D * di - k, D * up
    b = np.zeros(n)
    a_di[-1], a_lo[-1], a_up[-1] = 1.0, 0.0, 0.0
    b[-1] = p["drug_surface"]
    return np.maximum(_thomas(a_lo, a_di, a_up, b), 0.0)


def analytic_linear(p: dict, R_um: float, n: int = 161) -> np.ndarray:
    """一级消耗下球内浓度的闭式解，用于核对数值解。

        C(r)/C_s = (R/r) · sinh(φ r/R) / sinh(φ),    φ = R·sqrt(k/D)

    φ 就是 Thiele 模数。φ 小 = 反应慢于扩散 = 药能进去；
    φ 大 = 边扩散边被吃光 = 只有外壳有药。
    """
    r = np.linspace(0.0, R_um, n)
    phi = thiele(p, R_um)
    out = np.empty(n)
    with np.errstate(divide="ignore", invalid="ignore"):
        x = phi * r / R_um
        out = np.where(r > 1e-12,
                       (R_um / np.maximum(r, 1e-12)) * np.sinh(x) / np.sinh(phi),
                       1.0)
    out[0] = phi / np.sinh(phi)          # r→0 的极限
    return out * p["drug_surface"]


def thiele(p: dict, R_um: float) -> float:
    """Thiele 模数 φ = R·sqrt(k/D)。无量纲，决定穿透形状。"""
    return R_um * np.sqrt(p["rho_cell"] * p["k_bind"] / p["D_drug"])


def penetration_depth(p: dict, R_um: float, frac: float = 0.5,
                      n: int = 161) -> float:
    """药物浓度降到表面值 frac 倍处，离表面多深（µm）。"""
    if R_um <= 1e-9:
        return float("inf")
    r = np.linspace(0.0, R_um, n)
    C = solve_drug(p, R_um, n) / p["drug_surface"]
    idx = np.where(C >= frac)[0]
    if idx.size == 0:
        return 0.0
    if idx[0] == 0:
        return float(R_um)
    i = idx[0]
    w = (frac - C[i - 1]) / (C[i] - C[i - 1])
    return float(R_um - (r[i - 1] + w * (r[i] - r[i - 1])))


# ---------------------------------------------------------------------------
# 局部酸度与游离药
# ---------------------------------------------------------------------------


def local_pH(p: dict, O2: np.ndarray) -> np.ndarray:
    """氧亏缺驱动的酸化。缺氧 → 糖酵解 → 乳酸 → pH 下降。

    这是个简化：真要做该再解一个乳酸的扩散方程。这里用线性耦合，
    并把系数 dpH_per_hypoxia 显式放进先验，让它的不确定性进入结论。
    """
    deficit = 1.0 - np.clip(O2 / max(p["O2_surface"], 1e-12), 0.0, 1.0)
    return p["pH_surface"] - p["dpH_per_hypoxia"] * deficit


def free_fraction(p: dict, pH: np.ndarray) -> np.ndarray:
    """多柔比星是弱碱：只有中性形式容易跨膜。

        f_neutral = 1 / (1 + 10^(pKa − pH))

    胞外越酸，中性分数越小，能进细胞的越少 —— 原表第 17 行点名的"局部酸度"。
    """
    return 1.0 / (1.0 + 10.0 ** (p["pKa_drug"] - pH))


# ---------------------------------------------------------------------------
# 杀伤与读数
# ---------------------------------------------------------------------------


def profile(p: dict, R_um: float, T_h: float, n: int = 161,
            uniform_drug: bool = False, uniform_o2: bool = False) -> dict:
    """算出球内各处的氧、药、pH、增殖、杀伤与 T 小时后的细胞密度。

    uniform_drug / uniform_o2 是**反事实开关**：把其中一条梯度抹平成表面值，
    就能把"药进不去"和"细胞不分裂"两个原因拆开。
    """
    r = np.linspace(0.0, R_um, n) if R_um > 1e-9 else np.zeros(n)
    O2 = (np.full(n, p["O2_surface"]) if (uniform_o2 or R_um <= 1e-9)
          else solve_oxygen(p, R_um, n))
    Cd = (np.full(n, p["drug_surface"]) if (uniform_drug or R_um <= 1e-9)
          else solve_drug(p, R_um, n))
    pH = local_pH(p, O2)
    fn = free_fraction(p, pH)
    C_free = Cd * fn

    g = p["g_max"] * O2 / (p["K_g"] + O2)
    cyc = (g / max(p["g_max"], 1e-12)) ** p["m_cycle"]
    d_veh = np.full(n, p["d_base"])
    d_drug = p["d_base"] + p["k_kill"] * C_free * cyc

    ln_veh = (g - d_veh) * T_h
    ln_drug = (g - d_drug) * T_h
    # 体积权重 4πr²dr；R→0 时退化为均一权重
    w = r ** 2 if R_um > 1e-9 else np.ones(n)
    if w.sum() <= 0:
        w = np.ones(n)
    w = w / w.sum()
    return dict(r=r, O2=O2, drug=Cd, pH=pH, free=C_free, g=g, cyc=cyc,
                ln_veh=ln_veh, ln_drug=ln_drug, weight=w,
                N_veh=float(np.sum(w * np.exp(ln_veh))),
                N_drug=float(np.sum(w * np.exp(ln_drug))))


def inhibition(p: dict, R_um: float, T_h: float, n: int = 161,
               uniform_drug: bool = False, uniform_o2: bool = False) -> float:
    """整球平均的相对抑制率 —— 也就是**常规读数看到的那个数**。"""
    pr = profile(p, R_um, T_h, n, uniform_drug, uniform_o2)
    return 1.0 - pr["N_drug"] / max(pr["N_veh"], 1e-300)


def core_inhibition(p: dict, R_um: float, T_h: float, core_frac: float = 0.3,
                    n: int = 161) -> float:
    """只看核心（内层 core_frac 半径）的相对抑制率。

    整球平均和这个数的差，就是原表说的"整球平均会掩盖差异"的大小。
    """
    pr = profile(p, R_um, T_h, n)
    # 按**下标**切核心，不按浮点半径比较：r[i] 与 core_frac*R 在边界上
    # 会因最后一位的舍入而忽进忽出，一个格点的进出就能让 E 差 6e-3。
    i_core = int(round(core_frac * (n - 1)))
    m = np.zeros(n, dtype=bool)
    m[:max(i_core + 1, 1)] = True
    w = pr["weight"][m]
    w = w / max(w.sum(), 1e-300)
    nv = float(np.sum(w * np.exp(pr["ln_veh"][m])))
    nd = float(np.sum(w * np.exp(pr["ln_drug"][m])))
    return 1.0 - nd / max(nv, 1e-300)


def decompose(p: dict, R_um: float, T_h: float, n: int = 161) -> dict:
    """把失配拆成"药进不去"与"细胞不分裂"两份。

    四个反事实：
      both      两条梯度都在        = 真实肿瘤球
      no_drug_g 抹平药物梯度        → 剩下的失配全来自低氧静息
      no_o2_g   抹平氧梯度          → 剩下的失配全来自渗透
      neither   两条都抹平          = 单层
    """
    E_mono = inhibition(p, 0.0, T_h, n)
    E_both = inhibition(p, R_um, T_h, n)
    E_no_drug = inhibition(p, R_um, T_h, n, uniform_drug=True)
    E_no_o2 = inhibition(p, R_um, T_h, n, uniform_o2=True)
    total = (E_mono - E_both) * 100.0
    only_quiescence = (E_mono - E_no_drug) * 100.0   # 只留低氧
    only_penetration = (E_mono - E_no_o2) * 100.0    # 只留渗透
    s = only_quiescence + only_penetration
    return dict(
        E_monolayer=E_mono, E_spheroid=E_both,
        E_uniform_drug=E_no_drug, E_uniform_o2=E_no_o2,
        gap_total_pp=total,
        gap_quiescence_pp=only_quiescence,
        gap_penetration_pp=only_penetration,
        interaction_pp=total - s,
        share_quiescence=only_quiescence / s if abs(s) > 1e-12 else np.nan,
        share_penetration=only_penetration / s if abs(s) > 1e-12 else np.nan,
    )


def mismatch_gap(theta: dict, T_h: float, R_um: float | None = None,
                 n: int = 121) -> dict:
    """情境 = 单层 vs 肿瘤球。逐样本解 PDE。"""
    m = max(int(np.size(v)) for v in theta.values())
    Em, Es, core, pen, phi, o2c = ([] for _ in range(6))
    for j in range(m):
        p = {k: float(np.atleast_1d(v)[j if np.size(v) > 1 else 0])
             for k, v in theta.items()}
        R = p["R_spheroid"] if R_um is None else R_um
        Em.append(inhibition(p, 0.0, T_h, n))
        Es.append(inhibition(p, R, T_h, n))
        core.append(core_inhibition(p, R, T_h, n=n))
        pen.append(penetration_depth(p, R, n=n))
        phi.append(thiele(p, R))
        o2c.append(float(solve_oxygen(p, R, n)[0]))
    a = np.asarray
    return dict(E_monolayer=a(Em), E_spheroid=a(Es), E_core=a(core),
                gap_pp=(a(Em) - a(Es)) * 100.0,
                gap_core_pp=(a(Em) - a(core)) * 100.0,
                penetration_um=a(pen), thiele=a(phi), O2_core=a(o2c))


def gap_only(theta: dict, T_h: float, n: int = 81) -> np.ndarray:
    return mismatch_gap(theta, T_h, n=n)["gap_pp"]
