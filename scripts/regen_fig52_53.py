# -*- coding: utf-8 -*-
"""重绘图5-2(轨迹) / 图5-3(误差曲线) — 数据来自复算的 §5.2 仿真"""
import numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
plt.rcParams["font.sans-serif"] = ["Microsoft YaHei", "SimHei", "DejaVu Sans"]
plt.rcParams["axes.unicode_minus"] = False
WS = r"<LOCAL_PATH>"
z = np.load(WS+r"\lunar_curves_A.npz")
t, ep, ef = z["t"], z["err_pure"], z["err_fusion"]
pos, pure, fus = z["pos"], z["pure"], z["fusion"]

# 图5-2: 轨迹对比
fig, ax = plt.subplots(figsize=(7.4, 6.2), dpi=120)
ax.plot(pos[:,0], pos[:,1], "k-", lw=2.4, label="真实轨迹（割草机式折线）")
ax.plot(pure[:,0], pure[:,1], "r--", lw=1.8, label="纯惯导（无融合）")
ax.plot(fus[:,0], fus[:,1], "b-", lw=1.8, label="INS + 视觉里程计")
ax.set_xlabel("东向位置 (m)", fontsize=12.5)
ax.set_ylabel("北向位置 (m)", fontsize=12.5)
ax.set_title("Fig.5.2  月面漫游车真实轨迹、纯惯导与融合轨迹对比", fontsize=13)
ax.axis("equal"); ax.grid(True, ls=":", lw=0.6)
ax.legend(fontsize=11, loc="upper right")
fig.tight_layout(pad=0.8)
fig.savefig(WS+r"\fig5-2_new.png", dpi=120, facecolor="white")
plt.close(fig)

# 图5-3: 误差演化 (log)
fig, ax = plt.subplots(figsize=(8.6, 5.0), dpi=120)
ax.plot(t, ep, "r-", lw=1.8, label="纯惯导（无融合）")
ax.plot(t, ef, "b-", lw=1.5, label="INS + 视觉里程计")
ax.axhline(0.4, color="green", ls="--", lw=2.0, label="VO 观测噪声 ~ 0.4 m")
ax.set_yscale("log")
ax.set_xlabel("导航时间 t (s)", fontsize=12.5)
ax.set_ylabel("位置误差 (m, log 尺度)", fontsize=12.5)
ax.set_title("Fig.5.3  纯惯导与融合方案的位置误差随时间演化（对数坐标）", fontsize=13)
ax.grid(True, which="major", ls=":", lw=0.6)
ax.legend(fontsize=11, loc="lower right")
fig.tight_layout(pad=0.8)
fig.savefig(WS+r"\fig5-3_new.png", dpi=120, facecolor="white")
plt.close(fig)
print("fig5-2/5-3 done | pure_end %.1f m, fusion_end %.3f m, rms_pure %.1f, rms_fus %.3f"
      % (ep[-1], ef[-1], np.sqrt(np.mean(ep**2)), np.sqrt(np.mean(ef**2))))
