# -*- coding: utf-8 -*-
"""
统一第五章蒙特卡洛口径：全部改用 2.5%–97.5% 经验分位区间（标称 95% 分位区间），
重新生成 fig5-3 / fig5-4 / fig5-5 的中英文图件与统一统计 JSON。
先用旧 JSON 的 p5/p95 校验重算与原仿真逐点一致（同种子 1000+s）。
"""
import json, io, os, time, importlib.util
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

WS = r"<LOCAL_PATH>"
HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "_mc_unified")
os.makedirs(OUT, exist_ok=True)

# import-safe module with CFG and __main__ guard
spec = importlib.util.spec_from_file_location("lfs", os.path.join(WS, "lunar_fusion_sim.py"))
L = importlib.util.module_from_spec(spec)
spec.loader.exec_module(L)

old = json.load(open(os.path.join(WS, "mc_lunar_result.json"), encoding="utf-8"))
DOWNS = 800
stats = {}

for name in ["A", "B"]:
    T, BA, BG, NDA, NDG, seed0 = L.CFG[name]
    t0 = time.time()
    pure_end, fus_end, pure_rms, fus_rms = [], [], [], []
    pc, fc = [], []
    tidx = None
    for s in range(20):
        r, curves = L.run_config(name, T, BA, BG, NDA, NDG, 1000 + s)
        t, ep, ef = curves[0], curves[1], curves[2]
        j = min(int(T * L.FS), len(t) - 1)
        pure_end.append(float(ep[j])); fus_end.append(float(ef[j]))
        pure_rms.append(float(np.sqrt(np.mean(ep ** 2))))
        fus_rms.append(float(np.sqrt(np.mean(ef ** 2))))
        if tidx is None:
            tidx = np.linspace(0, len(ep) - 1, DOWNS).astype(int)
        pc.append(ep[tidx]); fc.append(ef[tidx])
    pc, fc = np.array(pc), np.array(fc)
    p5, p50, p95 = np.percentile(pc, [5, 50, 95], axis=0)
    o = old[name]["pure_band"]
    rel_err = max(
        float(np.max(np.abs(p5 - np.array(o["p5"])) / np.maximum(np.abs(o["p5"]), 1e-12))),
        float(np.max(np.abs(p50 - np.array(o["p50"])) / np.maximum(np.abs(o["p50"]), 1e-12))),
        float(np.max(np.abs(p95 - np.array(o["p95"])) / np.maximum(np.abs(o["p95"]), 1e-12))),
    )
    print(f"config {name}: 20 seeds done in {time.time()-t0:.1f}s | p5/p50/p95 vs old max rel err = {rel_err:.2e}", flush=True)
    assert rel_err < 1e-6, f"reproduction mismatch for {name}: {rel_err}"

    f_p2, f_p50, f_p97 = np.percentile(fc, [2.5, 50, 97.5], axis=0)
    p_p2, p_p50, p_p97 = np.percentile(pc, [2.5, 50, 97.5], axis=0)

    def q(arr):
        return dict(median=float(np.median(arr)), p2_5=float(np.percentile(arr, 2.5)),
                    p97_5=float(np.percentile(arr, 97.5)), min=float(np.min(arr)), max=float(np.max(arr)))

    stats[name] = dict(
        nseeds=20, T=T, err_dim="2D horizontal",
        t=(t[tidx]).tolist(),
        pure_end=q(pure_end), fusion_end=q(fus_end), pure_rms=q(pure_rms), fusion_rms=q(fus_rms),
        bands=dict(fp2=f_p2.tolist(), fp50=f_p50.tolist(), fp97=f_p97.tolist(),
                   pp2=p_p2.tolist(), pp50=p_p50.tolist(), pp97=p_p97.tolist()),
    )

# --- NCLT 8 seeds from saved npz curves + JSON checkpoints ---
seeds = [11, 22, 33, 44, 55, 66, 77, 88]
pc, fc = [], []
tgrid = None
pure_ck = {c: [] for c in [60, 300, 600, 1800, 3600]}
fus_ck = {c: [] for c in pure_ck}
pure_rms, fus_rms = [], []
for s in seeds:
    d = json.load(open(os.path.join(WS, f"nclt_result_{s}.json"), encoding="utf-8"))
    for c in pure_ck:
        pure_ck[c].append(d["checkpoints"][str(c)]["pure_ins_err_m"])
        fus_ck[c].append(d["checkpoints"][str(c)]["fusion_err_m"])
    z = np.load(os.path.join(WS, f"nclt_curves_{s}.npz"))
    if tgrid is None:
        tgrid = z["t"]
        tidx = np.linspace(0, len(z["err_pure"]) - 1, 700).astype(int)
    pc.append(z["err_pure"][tidx]); fc.append(z["err_fusion"][tidx])
    pure_rms.append(float(np.sqrt(np.mean(z["err_pure"] ** 2))))
    fus_rms.append(float(np.sqrt(np.mean(z["err_fusion"] ** 2))))
pc, fc = np.array(pc), np.array(fc)
fp2, fp50, fp97 = np.percentile(fc, [2.5, 50, 97.5], axis=0)
pp2, pp50, pp97 = np.percentile(pc, [2.5, 50, 97.5], axis=0)

def q(arr):
    return dict(median=float(np.median(arr)), p2_5=float(np.percentile(arr, 2.5)),
                p97_5=float(np.percentile(arr, 97.5)), min=float(np.min(arr)), max=float(np.max(arr)))

stats["NCLT"] = dict(
    nseeds=8, err_dim="3D",
    t=tgrid[tidx].tolist(),
    checkpoints={c: dict(pure=q(pure_ck[c]), fusion=q(fus_ck[c])) for c in pure_ck},
    pure_rms=q(pure_rms), fusion_rms=q(fus_rms),
    bands=dict(fp2=fp2.tolist(), fp50=fp50.tolist(), fp97=fp97.tolist(),
               pp2=pp2.tolist(), pp50=pp50.tolist(), pp97=pp97.tolist()),
)
json.dump(stats, open(os.path.join(HERE, "mc_unified_stats.json"), "w", encoding="utf-8"), indent=1)
print("saved mc_unified_stats.json", flush=True)

# --- plotting ---
def plot_lunar(name, outpath, cn=True):
    st = stats[name]; b = st["bands"]; t = np.array(st["t"])
    plt.rcParams["font.sans-serif"] = ["Microsoft YaHei", "SimHei", "DejaVu Sans"] if cn else ["Times New Roman", "DejaVu Serif"]
    plt.rcParams["font.family"] = "serif" if not cn else "sans-serif"
    plt.rcParams["mathtext.fontset"] = "stix"
    plt.rcParams["axes.unicode_minus"] = False
    fig, ax = plt.subplots(figsize=(8.8, 5.3), dpi=140)
    ax.fill_between(t, np.maximum(b["fp2"], 1e-6), b["fp97"], color="tab:blue", alpha=0.25,
                    label="INS+VO 融合 95% 区间 (p2.5–p97.5)" if cn else "INS+VO fusion, 95% band (p2.5–p97.5)")
    ax.plot(t, np.maximum(b["fp50"], 1e-6), color="tab:blue", lw=1.8,
            label="融合中位数 (20 seeds)" if cn else "Fusion median (20 seeds)")
    ax.plot(t, np.maximum(b["pp50"], 1e-10), color="red", lw=1.8,
            label="纯惯导中位数 (20 seeds)" if cn else "INS-only median (20 seeds)")
    ax.fill_between(t, np.maximum(b["pp2"], 1e-10), b["pp97"], color="red", alpha=0.12)
    ax.axhline(0.4, color="green", ls="--", lw=1.4,
               label="VO 观测噪声 0.4 m" if cn else "VO observation noise 0.4 m")
    ax.set_yscale("log"); ax.set_xlabel("导航时间 t (s)" if cn else "Navigation time $t$ (s)")
    ax.set_ylabel("水平位置误差 (m, log)" if cn else "Horizontal position error (m, log)")
    ax.grid(True, which="both", ls=":", lw=0.5, alpha=0.6)
    ax.legend(fontsize=9.5, loc="upper left", framealpha=0.92)
    fig.tight_layout(pad=0.6)
    fig.savefig(outpath, dpi=140, facecolor="white"); plt.close(fig)
    print("saved", outpath, flush=True)

plot_lunar("A", os.path.join(OUT, "fig5-3_fusion_err_cn.png"), True)
plot_lunar("A", os.path.join(OUT, "fig5-3_fusion_err_en.png"), False)
plot_lunar("B", os.path.join(OUT, "fig5-4_realvalidate_cn.png"), True)
plot_lunar("B", os.path.join(OUT, "fig5-4_realvalidate_en.png"), False)

def plot_nclt(outpath, cn=True):
    st = stats["NCLT"]; b = st["bands"]; t = np.array(st["t"])
    plt.rcParams["font.sans-serif"] = ["Microsoft YaHei", "SimHei", "DejaVu Sans"] if cn else ["Times New Roman", "DejaVu Serif"]
    plt.rcParams["font.family"] = "sans-serif" if cn else "serif"
    plt.rcParams["axes.unicode_minus"] = False
    fig, ax = plt.subplots(figsize=(8.8, 5.3), dpi=140)
    ax.fill_between(t, np.maximum(b["fp2"], 1e-3), b["fp97"], color="tab:blue", alpha=0.25,
                    label="融合 95% 区间 (p2.5–p97.5, 8 seeds)" if cn else "Fusion 95% band (p2.5–p97.5, 8 seeds)")
    ax.plot(t, np.maximum(b["fp50"], 1e-3), color="tab:blue", lw=1.8,
            label="融合中位数" if cn else "Fusion median")
    ax.plot(t, np.maximum(b["pp50"], 1e-1), color="red", lw=1.8,
            label="纯惯导中位数" if cn else "INS-only median")
    ax.fill_between(t, np.maximum(b["pp2"], 1e-1), b["pp97"], color="red", alpha=0.12)
    ax.axhline(0.3, color="green", ls="--", lw=1.4,
               label="定位观测噪声 ~0.3 m" if cn else "Positioning noise ~0.3 m")
    ax.set_yscale("log"); ax.set_xlabel("导航时间 t (s)" if cn else "Navigation time $t$ (s)")
    ax.set_ylabel("三维位置误差 (m, log)" if cn else "3D position error (m, log)")
    ax.grid(True, which="both", ls=":", lw=0.5, alpha=0.6)
    ax.legend(fontsize=9.5, loc="upper left", framealpha=0.92)
    fig.tight_layout(pad=0.6)
    fig.savefig(outpath, dpi=140, facecolor="white"); plt.close(fig)
    print("saved", outpath, flush=True)

plot_nclt(os.path.join(OUT, "fig5-5_nclt_cn.png"), True)
plot_nclt(os.path.join(OUT, "fig5-5_nclt_en.png"), False)

# --- print summary for tex writing ---
for k in ["A", "B"]:
    s = stats[k]
    print(f"== {k} == end med/p2.5/p97.5: pure {s['pure_end']['median']:.3g} [{s['pure_end']['p2_5']:.3g}, {s['pure_end']['p97_5']:.3g}]; "
          f"fusion {s['fusion_end']['median']:.3g} [{s['fusion_end']['p2_5']:.3g}, {s['fusion_end']['p97_5']:.3g}]")
    print(f"   rms: pure {s['pure_rms']['median']:.3g}, fusion {s['fusion_rms']['median']:.3g} [{s['fusion_rms']['p2_5']:.3g}, {s['fusion_rms']['p97_5']:.3g}]")
n = stats["NCLT"]
for c, v in n["checkpoints"].items():
    p, f = v["pure"], v["fusion"]
    print(f"== NCLT t={c}s: pure med {p['median']:.3g} [{p['p2_5']:.3g}, {p['p97_5']:.3g}] (min-max {p['min']:.3g}-{p['max']:.3g}); "
          f"fusion med {f['median']:.3g} [{f['p2_5']:.3g}, {f['p97_5']:.3g}]")
print(f"NCLT rms: pure med {n['pure_rms']['median']:.3g}, fusion med {n['fusion_rms']['median']:.3g} [{n['fusion_rms']['p2_5']:.3g}, {n['fusion_rms']['p97_5']:.3g}]")
