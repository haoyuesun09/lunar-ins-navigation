# -*- coding: utf-8 -*-
"""Regenerate the sensitivity figure (fig5-7) with English labels."""
import os, json
import numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

plt.rcParams["font.family"] = "serif"
plt.rcParams["font.serif"] = ["Times New Roman", "DejaVu Serif"]
plt.rcParams["mathtext.fontset"] = "stix"
plt.rcParams["axes.unicode_minus"] = False

D = json.load(open(r"<LOCAL_PATH> Thoughts\05-IMU_navigation"
                   r"\复算脚本\sensitivity_result.json"))
OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)),
                   "figures_en", "fig5-7_sensitivity.png")

ns = sorted(D["noise_sweep"], key=float)
nv = [D["noise_sweep"][k] for k in ns]
rs = sorted(D["rate_sweep"], key=float)
rv = [D["rate_sweep"][k] for k in rs]

fig, ax = plt.subplots(1, 2, figsize=(12.2, 4.6), dpi=120)

ax[0].plot([float(k) for k in ns], nv, "o-", color="tab:blue", lw=1.8, ms=6)
ax[0].set_xscale("log")
ax[0].set_xlabel(r"VO position observation noise $\sigma_{pos}$ (m)", fontsize=11.5)
ax[0].set_ylabel("Fused position error RMS (m)", fontsize=11.5)
ax[0].set_title(r"(a) Fused error floor vs VO observation noise (10 Hz)",
                fontsize=11.5)
ax[0].grid(True, which="both", ls=":", lw=0.5, alpha=0.6)

ax[1].plot([float(k) for k in rs], rv, "s-", color="tab:red", lw=1.8, ms=6)
ax[1].set_xscale("log")
ax[1].set_xlabel("Position correction update rate (Hz)", fontsize=11.5)
ax[1].set_ylabel("Fused position error RMS (m)", fontsize=11.5)
ax[1].set_title(r"(b) Fused error floor vs update rate ($\sigma_{pos}=0.4$ m)",
                fontsize=11.5)
ax[1].grid(True, which="both", ls=":", lw=0.5, alpha=0.6)

fig.tight_layout(pad=1.2)
fig.savefig(OUT, dpi=120, facecolor="white")
plt.close(fig)
print("saved", OUT)
