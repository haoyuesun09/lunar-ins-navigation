# -*- coding: utf-8 -*-
"""图5-9 v3: LogNorm 着色 + 诊断输出 + 修正标签"""
import numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.colors as mcolors
plt.rcParams["font.sans-serif"] = ["Microsoft YaHei", "SimHei", "DejaVu Sans"]
plt.rcParams["axes.unicode_minus"] = False
G0 = 1.625
OUT = r"<LOCAL_PATH>"

E = 100.0
eps_deg = np.logspace(np.log10(0.01), np.log10(5000), 240)
ba_ug   = np.logspace(np.log10(4),  np.log10(1e4), 220)
EPS = np.radians(eps_deg/3600.0)
BA  = ba_ug*1e-6*9.81
EPSg, BAg = np.meshgrid(EPS, BA, indexing="xy")
T2 = np.minimum((6*E/(G0*EPSg))**(1/3), np.sqrt(2*E/BAg))/60.0
print("T2 range: %.2f - %.2f min" % (T2.min(), T2.max()))
i_nav = np.argmin(np.abs(ba_ug-10)); j_nav = np.argmin(np.abs(eps_deg-0.01))
print("T2 at nav (0.01,10) = %.2f min" % T2[i_nav, j_nav])

fig, ax = plt.subplots(figsize=(9.2, 6.6), dpi=120)
norm = mcolors.LogNorm(vmin=0.3, vmax=40)
cf = ax.contourf(eps_deg, ba_ug, T2, levels=np.logspace(np.log10(0.3), np.log10(40), 25),
                 cmap="viridis", norm=norm)
cb = fig.colorbar(cf, ax=ax)
cb.set_label("所需重对齐周期 (min)", fontsize=12)
cb.set_ticks([0.5, 1, 2, 5, 10, 20, 40])
cb.set_ticklabels(["0.5", "1", "2", "5", "10", "20", "40"])
ax.set_xscale("log"); ax.set_yscale("log")
cs = ax.contour(eps_deg, ba_ug, T2, levels=[1.0], colors="white", linewidths=1.6)
ax.clabel(cs, fmt={1.0:"1 min"}, fontsize=11)

ax.plot(0.01, 10, "o", ms=9, mfc="red", mec="darkred", mew=1.4, zorder=5)
ax.text(0.014, 12.5, "导航级 (0.01°/h, 10 µg)", fontsize=10.5, ha="left", va="bottom")
ax.plot(8.0, 13, "o", ms=9, mfc="red", mec="darkred", mew=1.4, zorder=5)
ax.text(9.5, 10.5, "战术级 (ADIS16470)\n(8°/h, 13 µg)", fontsize=10.5, ha="left", va="center")
ax.plot(300.0, 1000, "o", ms=9, mfc="red", mec="darkred", mew=1.4, zorder=5)
ax.text(250.0, 1000, "消费级 MEMS (300°/h, 1 mg)", fontsize=10.5, ha="right", va="center")

ax.set_xlabel("陀螺零偏稳定性 (deg/hr)", fontsize=12.5)
ax.set_ylabel("加速度计零偏 (µg)", fontsize=12.5)
ax.set_title("控制纯惯导误差 < 100 m 所需重对齐周期\n（月球 g=1.625 m/s²；陀螺主导与加计主导取最小）", fontsize=13)
ax.grid(True, which="both", ls=":", lw=0.4, color="w", alpha=0.35)
fig.tight_layout(pad=0.8)
fig.savefig(OUT+r"\fig5-9_new.png", dpi=120, facecolor="white")
plt.close(fig)
print("fig5-9 v3 saved")
