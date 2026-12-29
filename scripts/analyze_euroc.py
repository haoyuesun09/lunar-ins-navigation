# -*- coding: utf-8 -*-
"""
EuRoC 结果分析（终版）：论文发散律定量对照 + 出图
  E1 none  原始 IMU
  E2 accel 仅补加计零偏 → 隔离陀螺驱动的 t³ 律
  E3 gyro  仅补陀螺零偏 → 隔离加计驱动的 t² 律
  E4 both  全补偿       → 残余（姿态泄漏 + 零偏估计误差）
对照：½·b_a·t² ; (g/6)·ε_h·t³ ; 重对齐准则 (5.6)
"""
import json
import numpy as np
import os

HERE = os.path.dirname(os.path.abspath(__file__))
R = json.load(open(os.path.join(HERE, "build", "euroc_results.json")))
G = 9.81
SEQS = ["V1_01_easy", "V1_02_medium", "V1_03_difficult"]
LABEL = {"V1_01_easy": "V1_01 easy", "V1_02_medium": "V1_02 medium",
         "V1_03_difficult": "V1_03 difficult"}

print("=" * 96)
print("EuRoC 真实 IMU（ADIS16448，200 Hz）+ Leica/Vicon 真值 · 论文发散律定量对照")
print("=" * 96)

print("\n【1】器件零偏（真值文件给出；导航系分量由初始姿态旋转得到）")
print(f"{'序列':<16}{'|b_a|(m/s²)':>11}{'|b_w|(rad/s)':>13}{'|b_w,h|导航系':>14}{'等效°/h':>10}")
for s in SEQS:
    ba = np.array(R[s]["runs"]["both"]["ba"]); bw = np.array(R[s]["runs"]["both"]["bw"])
    bwn = np.array(R[s]["runs"]["both"]["bw_n0"])
    bh = np.linalg.norm(bwn[:2])
    print(f"{s:<16}{np.linalg.norm(ba):11.4f}{np.linalg.norm(bw):13.5f}{bh:14.5f}"
          f"{np.degrees(bh)*3600:10.0f}")

print("\n【2】加计零偏 t² 律（E3 = 仅补陀螺，加计零偏保留）")
print(f"{'序列':<16}{'t(s)':>7}{'实测(m)':>11}{'½b_a t²(m)':>13}{'偏差':>9}")
for s in SEQS:
    r = R[s]["runs"]["gyro"]; t = np.array(r["t"]); ep = np.array(r["err_p"])
    bmag = np.linalg.norm(np.array(r["ba"]))
    for frac in (0.25, 0.5, 1.0):
        k = min(len(t) - 1, int(frac * (len(t) - 1)))
        pred = 0.5 * bmag * t[k] ** 2
        print(f"{s:<16}{t[k]:7.1f}{ep[k]:11.1f}{pred:13.1f}{(ep[k]-pred)/pred*100:+8.1f}%")
    print()

print("【3】陀螺零偏 t³ 律（E2 = 仅补加计，陀螺零偏保留；ε_h 取导航系水平分量）")
print(f"{'序列':<16}{'t(s)':>7}{'实测(m)':>11}{'(g/6)ε_h t³':>14}{'偏差':>9}{'增长幂':>8}")
for s in SEQS:
    r = R[s]["runs"]["accel"]; t = np.array(r["t"]); ep = np.array(r["err_p"])
    eh = np.linalg.norm(np.array(r["bw_n0"])[:2])
    m = (t > 0.5) & (ep < 200)
    p = np.polyfit(np.log(t[m]), np.log(ep[m]), 1)[0] if m.sum() > 5 else float("nan")
    for tt in (2.0, 3.0, 5.0, 8.0):
        k = int(np.argmin(np.abs(t - tt)))
        pred = (G / 6) * eh * t[k] ** 3
        print(f"{s:<16}{t[k]:7.1f}{ep[k]:11.2f}{pred:14.2f}{(ep[k]-pred)/pred*100:+8.1f}%{p:8.2f}")
    print()

print("【4】论文重对齐准则 (5.6) vs 实测越过 100 m 的时间（E1）")
print(f"{'序列':<16}{'t²项(s)':>9}{'t³项(s)':>9}{'t_ra(s)':>9}{'实测(s)':>9}{'偏差':>8}")
for s in SEQS:
    r = R[s]["runs"]["none"]; t = np.array(r["t"]); ep = np.array(r["err_p"])
    ba = np.array(r["ba"]); bwn = np.array(r["bw_n0"]); eh = np.linalg.norm(bwn[:2])
    t2 = np.sqrt(2 * 100 / np.linalg.norm(ba))
    t3 = (6 * 100 / (G * eh)) ** (1 / 3)
    tra = min(t2, t3)
    over = t[np.argmax(ep > 100)] if (ep > 100).any() else float("nan")
    print(f"{s:<16}{t2:9.1f}{t3:9.1f}{tra:9.1f}{over:9.1f}{(over-tra)/tra*100:+7.0f}%")

print("\n【5】E4 = 全补偿后的残余")
print(f"{'序列':<16}{'T(s)':>7}{'末端位置(m)':>12}{'末端姿态(°)':>12}{'等效残余零偏(m/s²)':>20}")
for s in SEQS:
    r = R[s]["runs"]["both"]; t = np.array(r["t"]); ep = np.array(r["err_p"])
    deq = 2 * ep[-1] / t[-1] ** 2
    print(f"{s:<16}{t[-1]:7.1f}{ep[-1]:12.1f}{np.degrees(r['err_att'][-1]):12.3f}{deq:20.4f}")

print("\n【6】对准与数据一致性")
for s in SEQS:
    rb = R[s]["runs"]["both"]
    print(f"{s}: |g|={rb['g_meas']:.4f} m/s² | ω_ie恢复={np.linalg.norm(R[s]['omega_hat']):.2e} rad/s"
          f" (标称 7.292e-05) | GT-vs-Vicon={R[s]['gt_vs_vicon']['rms']*100:.1f} cm")

# ---------------- 图 ----------------
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
plt.rcParams["font.family"] = ["Microsoft YaHei", "SimHei", "DejaVu Sans"]
plt.rcParams["axes.unicode_minus"] = False

fig, axes = plt.subplots(1, 3, figsize=(15.5, 4.8))
for ax, s in zip(axes, SEQS):
    t = np.array(R[s]["runs"]["none"]["t"])
    ba = np.array(R[s]["runs"]["both"]["ba"]); bwn = np.array(R[s]["runs"]["both"]["bw_n0"])
    eh = np.linalg.norm(bwn[:2])
    ax.loglog(t[1:], np.array(R[s]["runs"]["none"]["err_p"])[1:], "-", lw=1.3, label="E1 原始IMU")
    ax.loglog(t[1:], np.array(R[s]["runs"]["accel"]["err_p"])[1:], "--", lw=1.3, label="E2 仅补加计")
    ax.loglog(t[1:], np.array(R[s]["runs"]["gyro"]["err_p"])[1:], "-.", lw=1.3, label="E3 仅补陀螺")
    ax.loglog(t[1:], np.array(R[s]["runs"]["both"]["err_p"])[1:], ":", lw=1.6, label="E4 全补偿")
    tt = np.linspace(0.3, t[-1], 500)
    ax.loglog(tt, 0.5 * np.linalg.norm(ba) * tt ** 2, ":", c="gray", lw=1.1,
              label=r"$\frac{1}{2}b_a t^2$")
    ax.loglog(tt, (G / 6) * eh * tt ** 3, ":", c="brown", lw=1.1,
              label=r"$\frac{g}{6}\varepsilon_h t^3$")
    ax.axhline(100, color="r", lw=0.8, alpha=0.45)
    ax.text(t[-1] * 0.55, 120, "100 m", color="r", fontsize=8, alpha=0.8)
    ax.set_xlabel("时间 (s)"); ax.set_title(LABEL[s], fontsize=11)
    ax.grid(True, which="both", alpha=0.22); ax.set_ylim(1e-2, 3e5)
axes[0].set_ylabel("位置误差 (m)")
axes[0].legend(fontsize=7.2, loc="upper left")
fig.suptitle("EuRoC 真实 IMU 纯惯导递推位置误差 vs 论文第五章发散律预测（T=100 m 红线）", fontsize=12.5)
fig.tight_layout(rect=[0, 0, 1, 0.93])
out = os.path.join(HERE, "build", "euroc_fig1.png")
fig.savefig(out, dpi=150)
print(f"\n图已保存: {out}")
