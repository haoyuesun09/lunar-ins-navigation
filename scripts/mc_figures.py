# -*- coding: utf-8 -*-
"""由 mc_lunar_result.json 生成带 95% 置信带的误差演化图 (§5.2 config A / §5.3 config B)"""
import numpy as np, json, os, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
plt.rcParams["font.sans-serif"] = ["Microsoft YaHei", "SimHei", "DejaVu Sans"]
plt.rcParams["axes.unicode_minus"] = False
WS = r"<LOCAL_PATH>"
R = json.load(open(WS + r"\mc_lunar_result.json"))

def make(cfg, fname, title):
    d = R[cfg]; t_full = np.array(d["tgrid"])
    t = t_full[np.linspace(0, len(t_full)-1, len(d["pure_band"]["p50"])).astype(int)]
    pb = d["pure_band"]; fb = d["fusion_band"]
    fig, ax = plt.subplots(figsize=(8.8, 5.3), dpi=120)
    ax.fill_between(t, np.maximum(np.array(fb["p5"]),1e-6), np.array(fb["p95"]),
                    color="tab:blue", alpha=0.22, label="INS+VO 融合 95% 置信带 (20 seeds)")
    ax.plot(t, np.maximum(np.array(fb["p50"]),1e-6), color="tab:blue", lw=1.8, label="融合中位数")
    ax.plot(t, np.maximum(np.array(pb["p50"]),1e-10), color="red", lw=1.8, label="纯惯导中位数")
    ax.fill_between(t, np.maximum(np.array(pb["p5"]),1e-10), np.array(pb["p95"]),
                    color="red", alpha=0.12)
    ax.axhline(0.4, color="green", ls="--", lw=1.6, label="VO 观测噪声 0.4 m")
    ax.set_yscale("log"); ax.set_xlabel("导航时间 t (s)", fontsize=12)
    ax.set_ylabel("位置误差 (m, log)", fontsize=12); ax.set_title(title, fontsize=12.5)
    ax.grid(True, which="both", ls=":", lw=0.5, alpha=0.6)
    ax.legend(fontsize=10.5, loc="upper left")
    fig.tight_layout(pad=0.7)
    fig.savefig(os.path.join(WS, fname), dpi=120, facecolor="white"); plt.close(fig)
    print("saved", fname)

make("A", "fig5-3_mc.png", "Fig.5.3 纯惯导与融合误差演化·20种子95%置信带 (1 mg / 1°/h, §5.2)")
make("B", "fig5-4_mc.png", "Fig.5.4 ADIS16470 纯惯导与融合·20种子95%置信带 (§5.3)")
# 摘要指标
for cfg in ["A","B"]:
    d=R[cfg]
    print(cfg, "fusionRMS", round(d["fusion_rms"]["median"],3),
          f"[{round(d['fusion_rms']['lo'],3)},{round(d['fusion_rms']['hi'],3)}]",
          "pureEnd med", round(d["pure_end"]["median"],1),
          f"[{round(d['pure_end']['lo'],1)},{round(d['pure_end']['hi'],1)}]")
