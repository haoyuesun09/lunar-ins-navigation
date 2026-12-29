# -*- coding: utf-8 -*-
"""重绘图5-9(realign2d) / 图5-1(精度上限) / 图5-8(初始对准) —— 全部解析可复现"""
import numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
plt.rcParams["font.sans-serif"] = ["Microsoft YaHei", "SimHei", "DejaVu Sans"]
plt.rcParams["axes.unicode_minus"] = False
G0 = 1.625
OUT = r"<LOCAL_PATH>"

# ============ 图5-9: 重对齐周期二维设计图 (E=100 m) ============
E = 100.0
eps_deg = np.logspace(np.log10(0.01), np.log10(5000), 240)     # deg/hr
ba_ug   = np.logspace(np.log10(4),  np.log10(1e4), 220)        # ug
EPS = np.radians(eps_deg/3600.0)                                # rad/s
BA  = ba_ug*1e-6*9.81                                           # m/s^2
Tg = (6*E/(G0*EPS))**(1/3)/60.0                                 # gyro 主导 (min)
Ta = np.sqrt(2*E/BA)/60.0                                       # accel 主导 (min)

TT, BB = np.meshgrid(eps_deg, ba_ug, indexing="xy")
# Tmin 形状 (240,220)? -> 需要 meshgrid 对齐: 重新计算 2D
EPSg, BAg = np.meshgrid(EPS, BA, indexing="xy")
Tg2 = (6*E/(G0*EPSg))**(1/3)/60.0
Ta2 = np.sqrt(2*E/BAg)/60.0
T2 = np.minimum(Tg2, Ta2)

fig, ax = plt.subplots(figsize=(9.2, 6.6), dpi=120)
lv = np.logspace(-1, 4, 26)
cf = ax.contourf(eps_deg, ba_ug, T2, levels=lv, cmap="viridis")
cb = fig.colorbar(cf, ax=ax)
cb.set_label("所需重对齐周期 (min)", fontsize=12)
cb.set_ticks([0.1,1,10,60,600,1440,10000])
cb.set_ticklabels(["0.1","1","10","60","600","1440","10$^4$"])
ax.set_xscale("log"); ax.set_yscale("log")
# 1 min 等高线
cs = ax.contour(eps_deg, ba_ug, T2, levels=[1.0], colors="white", linewidths=1.6)
ax.clabel(cs, fmt={1.0:"1 min"}, fontsize=11)
# 器件标记点
pts = [(0.01, 10, "导航级\n(0.01°/h, 10 µg)", (-0.05, 0.42)),
       (8.0, 13, "战术级\n(ADIS16470)\n(8°/h, 13 µg)", (0.02, -0.14)),
       (300.0, 1000, "消费级 MEMS\n(300°/h, 1 mg)", (-0.24, 0.10))]
for x, y, label, (dx, dy) in pts:
    ax.plot(x, y, "o", ms=9, mfc="red", mec="darkred", mew=1.4, zorder=5)
    ax.text(x*(1+dx*0.05), y*(1+dy), label, fontsize=10.5,
            ha="left" if dx>=0 else "right", va="center")
ax.set_xlabel("陀螺零偏稳定性 (deg/hr)", fontsize=12.5)
ax.set_ylabel("加速度计零偏 (µg)", fontsize=12.5)
ax.set_title("控制纯惯导误差 < 100 m 所需重对齐周期\n（月球 g=1.625 m/s²；陀螺主导与加计主导取最小）", fontsize=13)
ax.grid(True, which="both", ls=":", lw=0.4, color="w", alpha=0.35)
fig.tight_layout(pad=0.8)
fig.savefig(OUT+r"\fig5-9_new.png", dpi=120, facecolor="white")
plt.close(fig)
print("fig5-9 done")

# ============ 图5-1: 纯惯导定位精度上限 (解析) ============
t = np.linspace(1, 3600, 500)
def drift(ba, eps):
    return np.maximum(0.5*ba*t**2, (G0/6)*eps*t**3)
cons = drift(1e-3*9.81, np.radians(10/3600.0))     # 消费级 1 mg, 10°/h
tac  = drift(0.1e-3*9.81, np.radians(0.1/3600.0))  # 战术级 0.1 mg, 0.1°/h
fig, ax = plt.subplots(figsize=(8.6, 5.2), dpi=120)
ax.loglog(t, cons, "r-", lw=2, label="消费级 MEMS (1 mg, 10°/h)")
ax.loglog(t, tac, "b-", lw=2, label="战术/航天级 (0.1 mg, 0.1°/h)")
for tc in [60, 300, 600, 1800, 3600]:
    ax.axvline(tc, color="gray", ls=":", lw=0.7, alpha=0.6)
ax.set_xlabel("导航时间 t (s)", fontsize=12.5)
ax.set_ylabel("位置误差上限 (m)", fontsize=12.5)
ax.set_title("不同等级 IMU 的纯惯导定位精度上限（月球 $g_0$=1.625 m/s²，对数坐标）", fontsize=12.5)
ax.grid(True, which="both", ls=":", lw=0.5, alpha=0.5)
ax.legend(fontsize=11.5, loc="upper left")
fig.tight_layout(pad=0.8)
fig.savefig(OUT+r"\fig5-1_new.png", dpi=120, facecolor="white")
plt.close(fig)
print("fig5-1 done")

# ============ 图5-8: 初始对准 (解析 + 表5.8 仿真点) ============
v, T = 0.5, 600.0
fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12.4, 4.9), dpi=120)
tt = np.linspace(0, T, 200)
ax1.plot(tt, v*tt*np.sin(np.radians(5)), "r-", lw=2, label="纯惯导（开环）")
ax1.axhline(0.15, color="b", lw=1.8, label="INS+位置修正融合")
ax1.axhline(0.4, color="g", ls="--", lw=1.8, label="VO 观测噪声 0.4 m")
ax1.set_xlabel("行驶时间 t (s)", fontsize=12); ax1.set_ylabel("位置误差 (m)", fontsize=12)
ax1.set_title("(a) 5° 初始航向误差（匀速直线）", fontsize=12.5)
ax1.grid(True, ls=":", lw=0.6); ax1.legend(fontsize=10.5, loc="upper left")
dpsi = np.array([1.0, 3.0, 5.0, 10.0])
sim = np.array([5.24, 15.71, 26.17, 52.29])          # 表5.8 仿真值
dd = np.linspace(0.5, 10, 100)
ax2.plot(dd, v*T*np.sin(np.radians(dd)), "k--", lw=1.5, label="$v\\,t\\,\\sin\\Delta\\psi$（解析）")
ax2.plot(dpsi, sim, "o", ms=8, mfc="red", mec="darkred", label="纯惯导仿真终点")
ax2.axhline(0.15, color="b", ls="--", lw=1.8, label="融合误差 (~0.15 m)")
ax2.set_xlabel("初始航向误差 (deg)", fontsize=12); ax2.set_ylabel("行驶终点误差 (m)", fontsize=12)
ax2.set_title("(b) 终点误差随初始对准误差的变化", fontsize=12.5)
ax2.grid(True, ls=":", lw=0.6); ax2.legend(fontsize=10.5, loc="upper left")
fig.tight_layout(pad=0.8)
fig.savefig(OUT+r"\fig5-8_new.png", dpi=120, facecolor="white")
plt.close(fig)
print("fig5-8 done")
