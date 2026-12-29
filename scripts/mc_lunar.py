# -*- coding: utf-8 -*-
"""Monte-Carlo over IMU noise seeds for §5.2 (config A) and §5.3 (config B).
Collects per-seed pure/fusion error curves (downsampled) + scalar metrics, for 95% bands."""
import numpy as np, json
import lunar_fusion_sim as L

NS = 20
DOWNS = 800

results = {}
for name in ["A", "B"]:
    T, BA, BG, NDA, NDG, seed0 = L.CFG[name]
    pure_m = []; fus_m = []; pure_rms = []; fus_rms = []
    pure_curves = []; fus_curves = []; tgrid = None
    for s in range(NS):
        r, curves = L.run_config(name, T, BA, BG, NDA, NDG, 1000 + s)
        t, ep, ef = r and curves[0], curves[1], curves[2]
        tgrid = t
        pure_m.append(r["checkpoints"][str(int(T))]["pure_m"] if str(int(T)) in r["checkpoints"] else ep[-1])
        fus_m.append(r["checkpoints"][str(int(T))]["fusion_m"] if str(int(T)) in r["checkpoints"] else ef[-1])
        pure_rms.append(np.sqrt(np.mean(ep**2)))
        fus_rms.append(np.sqrt(np.mean(ef**2)))
        idx = np.linspace(0, len(ep)-1, DOWNS).astype(int)
        pure_curves.append(ep[idx]); fus_curves.append(ef[idx])
    pure_curves = np.array(pure_curves); fus_curves = np.array(fus_curves)
    def band(arr):
        return dict(p5=np.percentile(arr,5,axis=0).tolist(),
                    p50=np.percentile(arr,50,axis=0).tolist(),
                    p95=np.percentile(arr,95,axis=0).tolist()).__class__ and {
            "p5": np.percentile(arr,5,axis=0).tolist(),
            "p50": np.percentile(arr,50,axis=0).tolist(),
            "p95": np.percentile(arr,95,axis=0).tolist()}
    results[name] = dict(
        nseeds=NS, T=T,
        pure_end=dict(median=float(np.median(pure_m)), lo=float(np.min(pure_m)), hi=float(np.max(pure_m)),
                      mean=float(np.mean(pure_m)), std=float(np.std(pure_m))),
        fusion_end=dict(median=float(np.median(fus_m)), lo=float(np.min(fus_m)), hi=float(np.max(fus_m)),
                        mean=float(np.mean(fus_m)), std=float(np.std(fus_m))),
        pure_rms=dict(median=float(np.median(pure_rms)), lo=float(np.min(pure_rms)), hi=float(np.max(pure_rms))),
        fusion_rms=dict(median=float(np.median(fus_rms)), lo=float(np.min(fus_rms)), hi=float(np.max(fus_rms))),
        tgrid=tgrid.tolist(),
        pure_band=band(pure_curves), fusion_band=band(fus_curves),
    )
    print(f"config {name}: fusion RMS median {results[name]['fusion_rms']['median']:.3f} "
          f"[{results[name]['fusion_rms']['lo']:.3f},{results[name]['fusion_rms']['hi']:.3f}] m; "
          f"pure end median {results[name]['pure_end']['median']:.1f} "
          f"[{results[name]['pure_end']['lo']:.1f},{results[name]['pure_end']['hi']:.1f}] m", flush=True)

with open("mc_lunar_result.json","w") as f: json.dump(results,f)
print("saved mc_lunar_result.json")
