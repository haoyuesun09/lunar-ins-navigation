# -*- coding: utf-8 -*-
"""聚合 8 个 NCLT 种子结果: 均值/中位/范围 + 95%置信带图 + 供正文引用的统计"""
import numpy as np, json, glob, os, re
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
plt.rcParams["font.sans-serif"] = ["Microsoft YaHei","SimHei","DejaVu Sans"]
plt.rcParams["axes.unicode_minus"] = False
WS = r"<LOCAL_PATH>"
seeds = [11,22,33,44,55,66,77,88]
CK = ["60","300","600","1800","3600"]
pure_ck = {c:[] for c in CK}; fus_ck = {c:[] for c in CK}
pure_rms=[]; fus_rms=[]
curves_p=[]; curves_f=[]; tgrid=None
for s in seeds:
    fj = WS + f"\\nclt_result_{s}.json"
    if not os.path.exists(fj): print("missing", s); continue
    d = json.load(open(fj))
    for c in CK:
        if c in d["checkpoints"]:
            pure_ck[c].append(d["checkpoints"][c]["pure_ins_err_m"])
            fus_ck[c].append(d["checkpoints"][c]["fusion_err_m"])
    pure_rms.append(d["rms_pure_3600"]); fus_rms.append(d["rms_fusion_3600"])
    npz = np.load(WS + f"\\nclt_curves_{s}.npz")
    if tgrid is None: tgrid = npz["t"]
    idx = np.linspace(0, len(npz["err_pure"])-1, 700).astype(int)
    curves_p.append(npz["err_pure"][idx]); curves_f.append(npz["err_fusion"][idx])
curves_p=np.array(curves_p); curves_f=np.array(curves_f)
stat = {"nseeds":len(curves_p),
        "checkpoints":{c:{"pure_med":float(np.median(pure_ck[c])),"pure_lo":float(np.min(pure_ck[c])),"pure_hi":float(np.max(pure_ck[c])),
                          "fus_med":float(np.median(fus_ck[c])),"fus_lo":float(np.min(fus_ck[c])),"fus_hi":float(np.max(fus_ck[c]))}
                       for c in CK if pure_ck[c]},
        "rms_pure":[float(np.median(pure_rms)),float(np.min(pure_rms)),float(np.max(pure_rms))],
        "rms_fusion":[float(np.median(fus_rms)),float(np.min(fus_rms)),float(np.max(fus_rms))]}
json.dump(stat, open(WS+"\\mc_nclt_result.json","w"), indent=1)
print(json.dumps(stat,indent=1))

tg = tgrid[idx]
fig,ax = plt.subplots(figsize=(8.8,5.3),dpi=120)
ax.plot(tg, np.maximum(np.median(curves_f,axis=0),1e-3), color="tab:blue", lw=1.8, label="融合中位数")
ax.fill_between(tg, np.maximum(np.percentile(curves_f,2.5,axis=0),1e-3), np.percentile(curves_f,97.5,axis=0), color="tab:blue", alpha=0.22, label="融合 95% 置信带 (8 seeds)")
ax.plot(tg, np.maximum(np.median(curves_p,axis=0),1e-1), color="red", lw=1.8, label="纯惯导中位数")
ax.fill_between(tg, np.maximum(np.percentile(curves_p,2.5,axis=0),1e-1), np.percentile(curves_p,97.5,axis=0), color="red", alpha=0.10)
ax.axhline(0.3, color="green", ls="--", lw=1.6, label="定位观测噪声 ~0.3 m")
ax.set_yscale("log"); ax.set_xlabel("导航时间 t (s)",fontsize=12); ax.set_ylabel("三维位置误差 (m, log)",fontsize=12)
ax.set_title("Fig.5.5 NCLT 真实 rover 轨迹·注入 MS-25 器件误差·8 种子 95% 置信带", fontsize=12)
ax.grid(True, which="both", ls=":", lw=0.5, alpha=0.6); ax.legend(fontsize=10, loc="upper left")
fig.tight_layout(pad=0.7); fig.savefig(WS+"\\fig5-6_mc.png",dpi=120,facecolor="white"); plt.close(fig)
print("saved fig5-6_mc.png")
