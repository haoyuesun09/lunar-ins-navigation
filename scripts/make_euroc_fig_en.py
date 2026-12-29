# -*- coding: utf-8 -*-
"""Regenerate the EuRoC figure (fig5-6) with English labels."""
import io, os, json
import numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

plt.rcParams["font.family"] = "serif"
plt.rcParams["font.serif"] = ["Times New Roman", "DejaVu Serif"]
plt.rcParams["mathtext.fontset"] = "stix"
plt.rcParams["axes.unicode_minus"] = False

WS = r"<LOCAL_PATH>"
OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)),
                   "figures_en", "fig5-6_euroc.png")

R = json.load(open(os.path.join(WS, "build", "euroc_results.json")))
G = 9.81
SEQS = ["V1_01_easy", "V1_02_medium", "V1_03_difficult"]
LABEL = {"V1_01_easy": "V1_01 easy", "V1_02_medium": "V1_02 medium",
         "V1_03_difficult": "V1_03 difficult"}

fig, axes = plt.subplots(1, 3, figsize=(13.6, 4.3), dpi=120, sharey=True)
for ax, s in zip(axes, SEQS):
    t = np.array(R[s]["runs"]["none"]["t"])
    ax.loglog(t[1:], np.array(R[s]["runs"]["none"]["err_p"])[1:], "-", lw=1.3,
              label="E1 raw IMU")
    ax.loglog(t[1:], np.array(R[s]["runs"]["accel"]["err_p"])[1:], "--", lw=1.3,
              label="E2 accel bias compensated")
    ax.loglog(t[1:], np.array(R[s]["runs"]["gyro"]["err_p"])[1:], "-.", lw=1.3,
              label="E3 gyro bias compensated")
    ax.loglog(t[1:], np.array(R[s]["runs"]["both"]["err_p"])[1:], ":", lw=1.6,
              label="E4 fully compensated")
    r = R[s]["runs"]["gyro"]
    bmag = np.linalg.norm(np.array(r["ba"]))
    ax.loglog(t[1:], 0.5 * bmag * t[1:] ** 2, color="gray", lw=1.1, alpha=0.9,
              label=r"$\frac{1}{2}b_a t^2$")
    ra = R[s]["runs"]["accel"]
    eh = np.linalg.norm(np.array(ra["bw_n0"])[:2])
    ax.loglog(t[1:], (G / 6) * eh * t[1:] ** 3, color="black", lw=1.1, alpha=0.9,
              label=r"$\frac{g}{6}\varepsilon_h t^3$")
    ax.axhline(100, color="r", ls="--", lw=1.0)
    ax.text(t[-1] * 0.55, 120, "100 m", color="r", fontsize=8, alpha=0.8)
    ax.set_xlabel("Time (s)")
    ax.set_title(LABEL[s], fontsize=11)
    ax.grid(True, which="both", ls=":", lw=0.5, alpha=0.6)
axes[0].set_ylabel("Position error (m)")
axes[0].legend(fontsize=7.6, loc="upper left", framealpha=0.92)
fig.suptitle("EuRoC real-IMU pure-inertial position error versus the divergence-law "
             "predictions of Section 5 (red line: 100 m)", fontsize=12)
fig.tight_layout(rect=[0, 0, 1, 0.94])
fig.savefig(OUT, dpi=120, facecolor="white")
plt.close(fig)
print("saved", OUT)
