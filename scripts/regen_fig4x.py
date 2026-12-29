# -*- coding: utf-8 -*-
"""重绘图4-1~4-6: 三模式×三策略 (与 moon_sim_trajs.npz 数据一致, MATLAB 风格)"""
import numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
plt.rcParams["font.sans-serif"] = ["Microsoft YaHei", "SimHei", "DejaVu Sans"]
plt.rcParams["axes.unicode_minus"] = False

WS = r"<LOCAL_PATH>"
z = np.load(WS+r"\moon_sim_trajs.npz")
modes = {"stationary": "静止", "translation": "匀加速直线", "rotation": "匀角圆周"}

for mode, cn in modes.items():
    true = z[f"{mode}_true"]; S1 = z[f"{mode}_S1"]; S2 = z[f"{mode}_S2"]; S3 = z[f"{mode}_S3"]
    # 轨迹图 (北-东平面)
    fig, ax = plt.subplots(figsize=(7.2, 5.8), dpi=120)
    ax.plot(true[:,1], true[:,0], "b-", lw=1.8, label="真实轨迹")
    ax.plot(S2[:,1],  S2[:,0],  "r--", lw=1.6, label="IMU解算（无公转）")
    ax.plot(S3[:,1],  S3[:,0],  "g-.", lw=1.6, label="IMU解算（无自转+公转）")
    ax.set_xlabel("East (m)"); ax.set_ylabel("North (m)")
    ax.set_title(f"轨迹对比 — 月球 — {cn}", fontsize=13)
    ax.axis("equal"); ax.grid(True, ls=":", lw=0.6)
    ax.legend(fontsize=10.5)
    fig.tight_layout(pad=0.8)
    n = {"stationary":1, "translation":3, "rotation":5}[mode]
    fig.savefig(WS+rf"\fig4-{n}_new.png", dpi=120, facecolor="white")
    plt.close(fig)

    # 误差曲线 (ln 尺度)
    t = np.arange(len(true))*0.01
    e2 = np.linalg.norm(S2-true, axis=1); e3 = np.linalg.norm(S3-true, axis=1)
    fig, ax = plt.subplots(figsize=(7.2, 5.2), dpi=120)
    ax.plot(t, np.log(np.maximum(e2, 1e-9)), color="#1f77b4", lw=1.8, label="未考虑公转")
    ax.plot(t, np.log(np.maximum(e3, 1e-9)), color="#ff7f0e", lw=1.8, label="未考虑公转+自转")
    ax.set_xlabel("t (s)"); ax.set_ylabel("ln(误差/m)")
    ax.set_title("不同解算方法的误差对比", fontsize=13)
    ax.grid(True, ls=":", lw=0.6); ax.legend(fontsize=11)
    fig.tight_layout(pad=0.8)
    fig.savefig(WS+rf"\fig4-{n+1}_new.png", dpi=120, facecolor="white")
    plt.close(fig)
    print(f"{mode}: fig4-{n} / fig4-{n+1} done | S2_end {e2[-1]:.2f} m, S3_end {e3[-1]:.2f} m")
print("all chapter-4 figures done")
