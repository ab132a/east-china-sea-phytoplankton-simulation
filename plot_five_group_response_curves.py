# -*- coding: utf-8 -*-
"""
plot_five_group_response_curves.py
五类群浮游植物温度-光照-营养盐响应曲线（东海北部 0-D 箱式模型，参数源：12.2.docx 参数表取值列）

方程（与 12.2.docx 中 OMML 公式一致）：
  Growth_i = mu0_i * fT_i * LI_i * LNUT_i * Phy_i
  fT_i     = exp(beta_i * T)                       （非 CYANO 基线；无高温抑制）
  LI_i     = (I/I0_i) * exp(1 - I/I0_i)            （Steele 型，I=I0 时 LI=1，之后光抑制）
  LNUT_i   = min(VN, VP)；DIA 再取 min(VN, VP, VSi)（Liebig 最小值）
  Vj_i     = NUT_j / (Kj_i * exp(beta_i*(T-TMEAN)) + NUT_j)，TMEAN=12 degC

低温门控（敏感性，未确认）：g(T)=1/(1+exp(A-slope*T))
  旧 CYANO: A=24, slope=2（OMML 公式 1+exp(24-2T)）
  PRO:      A=38, slope=2（参数表 PRO_lowT_A / PRO_lowT_slope）
  SYN:      A=40, slope 未在表中单列 -> 本脚本以 slope=2 作敏感性假设，图中虚线标注

运行：python3 plot_five_group_response_curves.py
输出：本目录下 PNG 图、PDF 合集、CSV 数据表、key_readings.json
绘图风格：白底、黑字、白底黑边图例（用户科研绘图习惯）
"""

import json
import os

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.backends.backend_pdf import PdfPages

OUT = os.path.dirname(os.path.abspath(__file__))

plt.rcParams.update(
    {
        # 本机 matplotlib 将 NotoSansCJK TTC 注册为 JP 面（字形覆盖所需汉字）；Windows 上可改 Microsoft YaHei
        "font.family": "Noto Sans CJK JP",
        "axes.unicode_minus": False,
        "figure.facecolor": "white",
        "axes.facecolor": "white",
        "savefig.facecolor": "white",
        "text.color": "black",
        "axes.edgecolor": "black",
        "axes.labelcolor": "black",
        "xtick.color": "black",
        "ytick.color": "black",
        "axes.grid": True,
        "grid.color": "#cccccc",
        "grid.linewidth": 0.6,
        "legend.facecolor": "white",
        "legend.edgecolor": "black",
        "legend.framealpha": 1.0,
        "font.size": 10,
    }
)

GROUPS = ["DIA", "DINO", "SYN", "PRO", "CRYPTO"]
CN = {
    "DIA": "硅藻 DIA",
    "DINO": "甲藻 DINO",
    "SYN": "聚球蓝细菌 SYN",
    "PRO": "原绿球藻 PRO",
    "CRYPTO": "隐藻 CRYPTO",
}
MU0 = {"DIA": 1.00, "DINO": 0.45, "SYN": 0.60, "PRO": 0.60, "CRYPTO": 0.70}  # day^-1, 0 degC
BETA = {"DIA": 0.050, "DINO": 0.065, "SYN": 0.064, "PRO": 0.064, "CRYPTO": 0.060}  # degC^-1
I0 = {"DIA": 100.0, "DINO": 120.0, "SYN": 120.0, "PRO": 60.0, "CRYPTO": 90.0}  # W m^-2
KN = {"DIA": 1.8, "DINO": 1.0, "SYN": 0.8, "PRO": 0.8, "CRYPTO": 1.8}  # mmol(N) m^-3
KP = {"DIA": 0.13, "DINO": 0.09, "SYN": 0.08, "PRO": 0.08, "CRYPTO": 0.11}  # mmol(P) m^-3
KS_DIA = 1.0  # mmol(Si) m^-3
R0 = {g: 0.069 for g in GROUPS}  # day^-1, 0 degC
KR = {"DIA": 0.065, "DINO": 0.064, "SYN": 0.064, "PRO": 0.065, "CRYPTO": 0.065}  # degC^-1
SR = {"DIA": 0.40, "DINO": 0.25, "SYN": 0.25, "PRO": 0.25, "CRYPTO": 0.25}  # m day^-1
H_BOX = 10.0  # m
TMEAN = 12.0  # degC
CHLN = {"DIA": 0.20, "DINO": 0.10, "SYN": 0.07, "PRO": 0.04, "CRYPTO": 0.10}  # mg Chl-a / mg N

STYLE = {
    "DIA": dict(color="#0b4f8a", ls="-", marker="o"),
    "DINO": dict(color="#d55e00", ls="--", marker="s"),
    "SYN": dict(color="#009e73", ls="-", marker="^"),
    "PRO": dict(color="#7b3294", ls="-.", marker="D"),
    "CRYPTO": dict(color="#8c564b", ls=":", marker="P"),
}


def mu_T(g, T):
    return MU0[g] * np.exp(BETA[g] * T)


def gate(T, A, slope):
    return 1.0 / (1.0 + np.exp(A - slope * T))


def L_I(g, I):
    x = np.asarray(I, dtype=float) / I0[g]
    return x * np.exp(1.0 - x)


def K_eff(K, g, T):
    return K * np.exp(BETA[g] * (T - TMEAN))


def V_nut(NUT, K, g, T):
    return NUT / (K_eff(K, g, T) + NUT)


def L_NUT(g, DIN, DIP, DSi, T):
    vals = [V_nut(DIN, KN[g], g, T), V_nut(DIP, KP[g], g, T)]
    if g == "DIA":
        vals.append(V_nut(DSi, KS_DIA, g, T))
    return np.min(vals, axis=0)


def plot_group(ax, x, y, g, label=None, lw=2.0, markevery=None):
    st = STYLE[g]
    ax.plot(
        x,
        y,
        color=st["color"],
        ls=st["ls"],
        lw=lw,
        marker=st["marker"],
        ms=4,
        markevery=markevery,
        label=label if label is not None else CN[g],
    )


def save(fig, name):
    path = os.path.join(OUT, name)
    fig.savefig(path, dpi=300, bbox_inches="tight")
    print("saved", path)
    return path


T = np.linspace(0, 32, 641)
I = np.linspace(0, 400, 801)
DINx = np.linspace(0, 10, 401)
DIPx = np.linspace(0, 0.6, 401)
DSIx = np.linspace(0, 10, 401)

figs = []

# ---------------- 图0 总览 2x3 ----------------
fig, axes = plt.subplots(2, 3, figsize=(15, 8.5))
ax = axes[0, 0]
for g in GROUPS:
    plot_group(ax, T, mu_T(g, T), g, markevery=80)
ax.axvspan(28, 32, color="#999999", alpha=0.15)
ax.text(30, 4.35, "28–32℃\n无高温抑制\n（外推区）", ha="center", va="top", fontsize=8)
ax.set_xlabel("温度 T (℃)")
ax.set_ylabel(r"$\mu(T)=\mu_0 e^{\beta T}$ (day$^{-1}$)")
ax.set_title("(a) 温度生长率（基线：纯指数）")
ax.set_xlim(0, 32)
ax.set_ylim(0, 4.8)
ax.legend(loc="upper left", fontsize=8)

ax = axes[0, 1]
ax.plot(T, gate(T, 24, 2), color="#666666", ls="-", lw=2, label="旧 CYANO: A=24, 斜率=2")
ax.plot(T, gate(T, 38, 2), color=STYLE["PRO"]["color"], ls="-.", lw=2, label="PRO: A=38, 斜率=2")
ax.plot(T, gate(T, 40, 2), color=STYLE["SYN"]["color"], ls="--", lw=2, label="SYN: A=40, 斜率=2（假设，待确认）")
for A, s, c in [(24, 2, "#666666"), (38, 2, STYLE["PRO"]["color"]), (40, 2, STYLE["SYN"]["color"])]:
    ax.plot([A / s], [0.5], marker="o", color=c, ms=6)
ax.axhline(0.5, color="black", lw=0.8, ls=":")
ax.set_xlabel("温度 T (℃)")
ax.set_ylabel(r"门控因子 $g(T)=1/(1+e^{A-sT})$")
ax.set_title("(b) 低温门控因子（敏感性方案）")
ax.set_xlim(0, 32)
ax.set_ylim(0, 1.05)
ax.legend(loc="lower right", fontsize=8)

ax = axes[0, 2]
for g in GROUPS:
    plot_group(ax, I, L_I(g, I), g, markevery=100)
    ax.plot([I0[g]], [1.0], marker="o", color=STYLE[g]["color"], ms=7, mfc="white", mew=1.6)
ax.set_xlabel(r"光合有效辐射 I (W m$^{-2}$)")
ax.set_ylabel(r"$L_I=(I/I_0)e^{1-I/I_0}$")
ax.set_title("(c) 光照响应（圆圈：各群最优光强 I0）")
ax.set_xlim(0, 400)
ax.set_ylim(0, 1.08)
ax.legend(loc="upper right", fontsize=8)

ax = axes[1, 0]
for g in GROUPS:
    plot_group(ax, DINx, V_nut(DINx, KN[g], g, TMEAN), g, markevery=50)
    ax.plot([KN[g]], [0.5], marker="o", color=STYLE[g]["color"], ms=6, mfc="white", mew=1.4)
ax.axhline(0.5, color="black", lw=0.8, ls=":")
ax.set_xlabel(r"DIN (mmol(N) m$^{-3}$)")
ax.set_ylabel(r"$V_N$（T=12℃）")
ax.set_title("(d) 氮限制响应（圆圈：V=0.5 的 KN）")
ax.set_xlim(0, 10)
ax.set_ylim(0, 1.02)
ax.legend(loc="lower right", fontsize=8)

ax = axes[1, 1]
for g in GROUPS:
    plot_group(ax, DIPx, V_nut(DIPx, KP[g], g, TMEAN), g, markevery=50)
    ax.plot([KP[g]], [0.5], marker="o", color=STYLE[g]["color"], ms=6, mfc="white", mew=1.4)
ax.axhline(0.5, color="black", lw=0.8, ls=":")
ax.set_xlabel(r"DIP (mmol(P) m$^{-3}$)")
ax.set_ylabel(r"$V_P$（T=12℃）")
ax.set_title("(e) 磷限制响应（圆圈：V=0.5 的 KP）")
ax.set_xlim(0, 0.6)
ax.set_ylim(0, 1.02)
ax.legend(loc="lower right", fontsize=8)

ax = axes[1, 2]
plot_group(ax, DSIx, V_nut(DSIx, KS_DIA, "DIA", TMEAN), "DIA", label="硅藻 DIA（唯一受硅限制）", markevery=50)
ax.plot([KS_DIA], [0.5], marker="o", color=STYLE["DIA"]["color"], ms=7, mfc="white", mew=1.6)
ax.axhline(0.5, color="black", lw=0.8, ls=":")
ax.annotate("KS=1.0 mmol(Si) m$^{-3}$", xy=(1.0, 0.5), xytext=(2.2, 0.35),
            arrowprops=dict(arrowstyle="->", color="black"), fontsize=9)
ax.set_xlabel(r"DSi (mmol(Si) m$^{-3}$)")
ax.set_ylabel(r"$V_{Si}$（T=12℃）")
ax.set_title("(f) 硅限制响应（仅 DIA）")
ax.set_xlim(0, 10)
ax.set_ylim(0, 1.02)
ax.legend(loc="lower right", fontsize=8)

fig.suptitle("五类群浮游植物响应曲线总览（参数：12.2.docx 取值列；SYN 与 PRO 在温度/氮/磷上重合）", fontsize=13)
fig.tight_layout(rect=[0, 0, 1, 0.96])
figs.append(fig)
save(fig, "fig0_overview_6panel.png")

# ---------------- 图1 温度详细 ----------------
fig, axes = plt.subplots(1, 2, figsize=(13, 5.2))
ax = axes[0]
for g in GROUPS:
    plot_group(ax, T, mu_T(g, T), g, markevery=80)
ax.plot(T, mu_T("PRO", T) * gate(T, 38, 2), color=STYLE["PRO"]["color"], ls="--", lw=1.4,
        label="PRO + 门控(A=38,斜率=2)")
ax.plot(T, mu_T("SYN", T) * gate(T, 40, 2), color=STYLE["SYN"]["color"], ls="--", lw=1.4,
        label="SYN + 门控(A=40,斜率=2 假设)")
ax.axvspan(28, 32, color="#999999", alpha=0.15)
ax.text(30, 0.25, "28–32℃：模型仍指数上升\n热浪情景须先加高温抑制", ha="center", fontsize=8)
ax.set_xlabel("温度 T (℃)")
ax.set_ylabel(r"$\mu(T)$ (day$^{-1}$)")
ax.set_title("(a) 生长率：基线（实线等）与门控敏感性（细虚线）")
ax.set_xlim(0, 32)
ax.set_ylim(0, 4.8)
ax.legend(loc="upper left", fontsize=8)

ax = axes[1]
for g in GROUPS:
    ax.plot(T, np.exp(BETA[g] * (T - TMEAN)), color=STYLE[g]["color"], ls=STYLE[g]["ls"], lw=2,
            label=f"{CN[g]} β={BETA[g]:.3f}")
ax.axhline(1.0, color="black", lw=0.8, ls=":")
ax.axvline(TMEAN, color="black", lw=0.8, ls=":")
ax.set_xlabel("温度 T (℃)")
ax.set_ylabel(r"有效半饱和放大倍数 $e^{\beta(T-12)}$")
ax.set_title("(b) 营养盐半饱和的温度修正（T>12℃ 时 K 变大、限制变强）")
ax.set_xlim(0, 32)
ax.legend(loc="upper left", fontsize=8)
fig.suptitle("图1 温度响应详细图", fontsize=13)
fig.tight_layout(rect=[0, 0, 1, 0.92])
figs.append(fig)
save(fig, "fig1_temperature_response.png")

# ---------------- 图2 光照详细 ----------------
fig, axes = plt.subplots(1, 2, figsize=(13, 5.2))
ax = axes[0]
for g in GROUPS:
    plot_group(ax, I, L_I(g, I), g, markevery=100)
    ax.plot([I0[g]], [1.0], marker="o", color=STYLE[g]["color"], ms=7, mfc="white", mew=1.6)
ax.set_xlabel(r"I (W m$^{-2}$)")
ax.set_ylabel(r"$L_I$")
ax.set_title("(a) 纯光照响应因子（峰值在 I=I0）")
ax.set_xlim(0, 400)
ax.set_ylim(0, 1.08)
ax.legend(loc="upper right", fontsize=8)

ax = axes[1]
Tref = 20.0
for g in GROUPS:
    plot_group(ax, I, mu_T(g, Tref) * L_I(g, I), g,
               label=f"{CN[g]} μ(20℃)={mu_T(g, Tref):.2f}", markevery=100)
ax.set_xlabel(r"I (W m$^{-2}$)")
ax.set_ylabel(r"$\mu(20℃)\cdot L_I$ (day$^{-1}$)")
ax.set_title("(b) 20℃ 时光照调节后的生长率（营养盐不限制）")
ax.set_xlim(0, 400)
ax.legend(loc="upper right", fontsize=8)
fig.suptitle("图2 光照响应详细图", fontsize=13)
fig.tight_layout(rect=[0, 0, 1, 0.92])
figs.append(fig)
save(fig, "fig2_light_response.png")

# ---------------- 图3 营养盐 + 温度修正 ----------------
fig, axes = plt.subplots(2, 2, figsize=(13, 9))
ax = axes[0, 0]
for g in GROUPS:
    plot_group(ax, DINx, V_nut(DINx, KN[g], g, TMEAN), g, markevery=50)
ax.axhline(0.5, color="black", lw=0.8, ls=":")
ax.set_xlabel(r"DIN (mmol(N) m$^{-3}$)")
ax.set_ylabel(r"$V_N$（12℃）")
ax.set_title("(a) 氮响应（参考温度 12℃）")
ax.set_xlim(0, 10)
ax.set_ylim(0, 1.02)
ax.legend(loc="lower right", fontsize=8)

ax = axes[0, 1]
for g in GROUPS:
    plot_group(ax, DIPx, V_nut(DIPx, KP[g], g, TMEAN), g, markevery=50)
ax.axhline(0.5, color="black", lw=0.8, ls=":")
ax.set_xlabel(r"DIP (mmol(P) m$^{-3}$)")
ax.set_ylabel(r"$V_P$（12℃）")
ax.set_title("(b) 磷响应（参考温度 12℃）")
ax.set_xlim(0, 0.6)
ax.set_ylim(0, 1.02)
ax.legend(loc="lower right", fontsize=8)

ax = axes[1, 0]
for g in GROUPS:
    ax.plot(T, V_nut(2.0, KN[g], g, T), color=STYLE[g]["color"], ls=STYLE[g]["ls"], lw=2, label=CN[g])
ax.set_xlabel("温度 T (℃)")
ax.set_ylabel(r"$V_N$（DIN=2）")
ax.set_title("(c) 固定 DIN=2 时升温使氮限制变强")
ax.set_xlim(0, 32)
ax.set_ylim(0, 1.02)
ax.legend(loc="lower left", fontsize=8)

ax = axes[1, 1]
for g in GROUPS:
    ax.plot(T, V_nut(0.05, KP[g], g, T), color=STYLE[g]["color"], ls=STYLE[g]["ls"], lw=2, label=CN[g])
ax.set_xlabel("温度 T (℃)")
ax.set_ylabel(r"$V_P$（DIP=0.05）")
ax.set_title("(d) 固定 DIP=0.05 时升温使磷限制变强")
ax.set_xlim(0, 32)
ax.set_ylim(0, 1.02)
ax.legend(loc="lower left", fontsize=8)
fig.suptitle("图3 营养盐响应与温度修正", fontsize=13)
fig.tight_layout(rect=[0, 0, 1, 0.96])
figs.append(fig)
save(fig, "fig3_nutrient_response.png")

# ---------------- 图4 净比生长诊断 ----------------
def mu_net(g, T, Ival, DIN, DIP, DSi):
    gross = mu_T(g, T) * L_I(g, Ival) * L_NUT(g, DIN, DIP, DSi, T)
    resp = R0[g] * np.exp(KR[g] * T)
    sink = SR[g] / H_BOX
    return gross - resp - sink


fig, axes = plt.subplots(1, 2, figsize=(13, 5.2), sharey=True)
scenarios = [
    ("(a) I=100, DIN=2, DIP=0.10, DSi=5", 100.0, 2.0, 0.10, 5.0),
    ("(b) 低磷：I=100, DIN=2, DIP=0.03, DSi=5", 100.0, 2.0, 0.03, 5.0),
]
for ax, (title, Ival, DIN, DIP, DSi) in zip(axes, scenarios):
    for g in GROUPS:
        plot_group(ax, T, mu_net(g, T, Ival, DIN, DIP, DSi), g, markevery=80)
    ax.axhline(0, color="black", lw=1.0)
    ax.axvspan(28, 32, color="#999999", alpha=0.15)
    ax.set_xlabel("温度 T (℃)")
    ax.set_title(title)
    ax.set_xlim(0, 32)
    ax.legend(loc="upper left", fontsize=8)
axes[0].set_ylabel(r"净比生长率 (day$^{-1}$)：生长$-$呼吸$-$沉降")
fig.suptitle("图4 净比生长率诊断（不含死亡与摄食；死亡一次/二次形式待确认）", fontsize=13)
fig.tight_layout(rect=[0, 0, 1, 0.92])
figs.append(fig)
save(fig, "fig4_net_growth_diagnostic.png")

with PdfPages(os.path.join(OUT, "five_group_response_curves.pdf")) as pdf:
    for f in figs:
        pdf.savefig(f, bbox_inches="tight")
print("saved pdf")

# ---------------- 数值读数 ----------------
readings = {}

Tlist = [0, 5, 10, 15, 20, 25, 28, 30, 32]
rows = []
for Tv in Tlist:
    row = {"T_degC": Tv}
    for g in GROUPS:
        row[f"mu_{g}_per_day"] = round(float(mu_T(g, Tv)), 4)
    rows.append(row)
pd.DataFrame(rows).to_csv(os.path.join(OUT, "temperature_growth_rates.csv"), index=False, encoding="utf-8-sig")
readings["mu_table"] = rows
readings["Q10"] = {g: round(float(np.exp(10 * BETA[g])), 4) for g in GROUPS}

# 交叉温度
cross = []
for i, gi in enumerate(GROUPS):
    for gj in GROUPS[i + 1:]:
        if BETA[gi] == BETA[gj]:
            cross.append({"pair": f"{gi}-{gj}", "T_cross_degC": None, "note": "beta相同，无交叉（恒等或恒差）"})
        else:
            tc = np.log(MU0[gj] / MU0[gi]) / (BETA[gi] - BETA[gj])
            cross.append({"pair": f"{gi}-{gj}", "T_cross_degC": round(float(tc), 2),
                          "note": "0-32℃内交叉" if 0 <= tc <= 32 else "0-32℃外"})
pd.DataFrame(cross).to_csv(os.path.join(OUT, "crossover_temperatures.csv"), index=False, encoding="utf-8-sig")
readings["crossovers"] = cross

# 排序
readings["mu_ranking"] = {}
for Tv in [5, 10, 15, 20, 25, 30]:
    order = sorted(GROUPS, key=lambda g: -mu_T(g, Tv))
    readings["mu_ranking"][str(Tv)] = [f"{g}={mu_T(g, Tv):.3f}" for g in order]

# 门控
readings["gate"] = {}
for name, (A, s) in {"CYANO_old": (24, 2), "PRO": (38, 2), "SYN_assumed_slope2": (40, 2)}.items():
    readings["gate"][name] = {
        "T50_degC": A / s,
        "g_at_T": {str(Tv): round(float(gate(Tv, A, s)), 4) for Tv in [10, 15, 19, 20, 21, 25]},
    }
readings["gated_mu"] = {}
for Tv in [10, 15, 20, 25, 30]:
    readings["gated_mu"][str(Tv)] = {
        "PRO_gated": round(float(mu_T("PRO", Tv) * gate(Tv, 38, 2)), 4),
        "SYN_gated_assumed": round(float(mu_T("SYN", Tv) * gate(Tv, 40, 2)), 4),
        "baseline_SYN_PRO": round(float(mu_T("PRO", Tv)), 4),
    }

# 光照
Ilist = [20, 50, 60, 100, 120, 150, 200, 300, 400]
rows = []
for Iv in Ilist:
    row = {"I_W_m2": Iv}
    for g in GROUPS:
        row[f"LI_{g}"] = round(float(L_I(g, Iv)), 4)
    rows.append(row)
pd.DataFrame(rows).to_csv(os.path.join(OUT, "light_response_key_values.csv"), index=False, encoding="utf-8-sig")
readings["light_table"] = rows


def dominance_intervals(values_fn, xs):
    """values_fn(g, xs)->array; 返回每个 x 上并列最高者压缩区间。"""
    M = np.vstack([values_fn(g, xs) for g in GROUPS])
    mx = M.max(axis=0)
    labels = []
    for j in range(len(xs)):
        winners = tuple(GROUPS[k] for k in range(len(GROUPS)) if abs(M[k, j] - mx[j]) < 1e-9)
        labels.append(winners)
    intervals = []
    start = 0
    for j in range(1, len(xs) + 1):
        if j == len(xs) or labels[j] != labels[start]:
            intervals.append({"range": [round(float(xs[start]), 1), round(float(xs[j - 1]), 1)],
                              "winners": list(labels[start])})
            start = j
    return intervals


Iscan = np.linspace(0, 500, 1001)
readings["light_dominance_LI_only"] = dominance_intervals(lambda g, x: L_I(g, x), Iscan)
readings["light_dominance_mu20_LI"] = dominance_intervals(lambda g, x: mu_T(g, 20.0) * L_I(g, x), Iscan)

# 营养盐
rows = []
for g in GROUPS:
    row = {"group": g, "KN_mmolN_m3": KN[g], "KP_mmolP_m3": KP[g]}
    for Tv in [5, 12, 20, 25, 30]:
        row[f"KN_eff_T{Tv}"] = round(float(K_eff(KN[g], g, Tv)), 4)
        row[f"KP_eff_T{Tv}"] = round(float(K_eff(KP[g], g, Tv)), 4)
    rows.append(row)
pd.DataFrame(rows).to_csv(os.path.join(OUT, "nutrient_half_saturation.csv"), index=False, encoding="utf-8-sig")
readings["Keff_table"] = rows

rows = []
for DINv, DIPv, DSIv, Tv in [(2.0, 0.05, 5.0, 12.0), (2.0, 0.05, 5.0, 20.0), (2.0, 0.10, 5.0, 20.0),
                             (0.5, 0.02, 2.0, 25.0), (5.0, 0.20, 10.0, 20.0)]:
    row = {"DIN": DINv, "DIP": DIPv, "DSi": DSIv, "T": Tv}
    for g in GROUPS:
        vn = float(V_nut(DINv, KN[g], g, Tv))
        vp = float(V_nut(DIPv, KP[g], g, Tv))
        row[f"VN_{g}"] = round(vn, 4)
        row[f"VP_{g}"] = round(vp, 4)
        if g == "DIA":
            row["VSi_DIA"] = round(float(V_nut(DSIv, KS_DIA, g, Tv)), 4)
        row[f"LNUT_{g}"] = round(float(L_NUT(g, DINv, DIPv, DSIv, Tv)), 4)
    rows.append(row)
pd.DataFrame(rows).to_csv(os.path.join(OUT, "low_nutrient_limitation_examples.csv"), index=False, encoding="utf-8-sig")
readings["nutrient_examples"] = rows

# 限制因子身份（示例情景）
def limiting(g, DIN, DIP, DSi, T):
    d = {"N": float(V_nut(DIN, KN[g], g, T)), "P": float(V_nut(DIP, KP[g], g, T))}
    if g == "DIA":
        d["Si"] = float(V_nut(DSi, KS_DIA, g, T))
    return min(d, key=d.get), {k: round(v, 4) for k, v in d.items()}


readings["limiting_examples"] = {}
for name, (DINv, DIPv, DSIv, Tv) in {
    "DIN2_DIP0.05_DSi5_T20": (2.0, 0.05, 5.0, 20.0),
    "DIN2_DIP0.10_DSi5_T20": (2.0, 0.10, 5.0, 20.0),
    "DIN0.5_DIP0.02_DSi2_T25": (0.5, 0.02, 2.0, 25.0),
}.items():
    readings["limiting_examples"][name] = {g: limiting(g, DINv, DIPv, DSIv, Tv)[0] for g in GROUPS}

# 净生长
readings["net_growth"] = {}
for name, (Ival, DIN, DIP, DSi) in {"DIP0.10": (100.0, 2.0, 0.10, 5.0), "DIP0.03_lowP": (100.0, 2.0, 0.03, 5.0)}.items():
    entry = {}
    for g in GROUPS:
        y = mu_net(g, T, Ival, DIN, DIP, DSi)
        zeros = []
        for k in np.where(np.diff(np.sign(y)) != 0)[0]:
            # 线性插值求零点，并标注方向（up：由负转正；down：由正转负）
            t0, t1, y0, y1 = T[k], T[k + 1], y[k], y[k + 1]
            tc = round(float(t0 - y0 * (t1 - t0) / (y1 - y0)), 2)
            zeros.append({"T_degC": tc, "direction": "up" if y1 > y0 else "down"})
        imax = int(np.argmax(y))
        entry[g] = {
            "zero_crossings": zeros,
            "net_at_10": round(float(mu_net(g, 10.0, Ival, DIN, DIP, DSi)), 4),
            "net_at_20": round(float(mu_net(g, 20.0, Ival, DIN, DIP, DSi)), 4),
            "net_at_25": round(float(mu_net(g, 25.0, Ival, DIN, DIP, DSi)), 4),
            "net_at_30": round(float(mu_net(g, 30.0, Ival, DIN, DIP, DSi)), 4),
            "max_net_in_0_32": round(float(y[imax]), 4),
            "T_at_max": round(float(T[imax]), 2),
        }
    readings["net_growth"][name] = entry
    readings["net_growth"][name + "_ranking_at_20"] = sorted(GROUPS, key=lambda g: -entry[g]["net_at_20"])
    readings["net_growth"][name + "_ranking_at_25"] = sorted(GROUPS, key=lambda g: -entry[g]["net_at_25"])

# N/P 限制转换阈值：VN<VP 当且仅当 DIN/DIP < KN/KP（温度修正同 beta 而抵消，摩尔比）
readings["NP_threshold_molar_DIN_over_DIP"] = {g: round(KN[g] / KP[g], 3) for g in GROUPS}
# DIA 硅限制阈值：VSi<VN 当且仅当 DSi/DIN < KS/KN；VSi<VP 当且仅当 DSi/DIP < KS/KP
readings["DIA_Si_thresholds"] = {
    "DSi_over_DIN_below": round(KS_DIA / KN["DIA"], 3),
    "DSi_over_DIP_below": round(KS_DIA / KP["DIA"], 3),
}

# 呼吸与沉降读数
readings["respiration_at_T"] = {str(Tv): {g: round(float(R0[g] * np.exp(KR[g] * Tv)), 4) for g in GROUPS} for Tv in [10, 20, 25, 30]}
readings["sinking_loss_per_day"] = {g: SR[g] / H_BOX for g in GROUPS}

with open(os.path.join(OUT, "key_readings.json"), "w", encoding="utf-8") as f:
    json.dump(readings, f, ensure_ascii=False, indent=2)

print(json.dumps(readings, ensure_ascii=False, indent=2))
print("DONE")
