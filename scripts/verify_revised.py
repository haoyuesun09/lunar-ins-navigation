# -*- coding: utf-8 -*-
"""修订版校验：1) 关键字模糊匹配 2) tex->pdf 归一化句子级 diff（查被吞正文）"""
import io, re, difflib
import pymupdf as fitz

doc = fitz.open("main.pdf")
pdf = "\n".join(p.get_text() for p in doc)
print("pages =", doc.page_count, " pdf chars =", len(pdf))

# ---------- 1. 关键字（用归一化后的宽松匹配） ----------
def norm(t):
    t = t.replace("−", "-").replace("–", "-").replace("—", "-")
    t = re.sub(r"\s+", "", t)
    return t

np_ = norm(pdf)
keys = [
 ("E1 半句找回",   "把“惯性推算＋周期性外部观测校准”这条路线立了起来"),
 ("E4 2π 角速度",  "1.07×10"),
 ("E4 2.4 量级",   "低约2.4个数量级"),
 ("E5 五个数量级", "高出约五个数量级"),
 ("E5 2.2e5",      "2.2×10"),
 ("E3 比值",       "比值仅约1.2×10"),
 ("E2 LT 值",      "2.5×10"),
 ("E2 LT 位移",    "0.31"),
 ("E2 J 值",       "8.7×10"),
 ("E2 主导性",     "三者中最大的一项"),
 ("表3.1 LT 行",   "0.31m"),
 ("L3 表5.8",      "表5.8"),
 ("L2 四项",       "归结为以下四项"),
 ("L-concl 0.31",  "≤0.31m"),
 ("L4 第四章",     "第四章三种运动模式的对比仿真"),
 ("C2 600行",      "千米级/百米级"),
 ("C1 EN 三段",    "comprisesthreeparts"),
 ("C1 EN NCLT",    "steady-statefusederrorabout1--3m"),
]
print("\n-- 关键字 --")
bad = 0
for name, k in keys:
    ok = norm(k) in np_
    if not ok: bad += 1
    print(("  OK   " if ok else "  FAIL "), name)

# ---------- 2. tex -> pdf 归一化句子 diff ----------
tex = io.open("main.tex", encoding="utf-8").read()

def strip_tex(t):
    t = t.replace(r"\%", "\x01")          # 先保护转义百分号
    t = re.sub(r"(?m)(?<!\\)%.*$", "", t)  # 去注释
    t = re.sub(r"\\begin\{(lstlisting|verbatim)\}.*?\\end\{\1\}", " ", t, flags=re.S)
    t = t.replace("\x01", "%")
    t = re.sub(r"\\[a-zA-Z]+\*?", " ", t)  # 去命令
    t = re.sub(r"[{}$&\\~^_]", " ", t)
    t = re.sub(r"[ \t]+", " ", t)
    return t

def sents(t):
    return [s.strip() for s in re.split(r"[。\n]", t) if len(s.strip()) > 25]

ts = sents(strip_tex(tex))
ps = sents(strip_tex(pdf))
pblob = "  ".join(ps)
print("\n-- tex 句子数 %d / pdf 句子数 %d --" % (len(ts), len(ps)))
missing = []
for s in ts:
    if s in pblob:
        continue
    hit = any(difflib.SequenceMatcher(None, s, p).ratio() > 0.90 for p in ps)
    if not hit:
        missing.append(s)
print("tex 中有、pdf 中找不到的句子: %d" % len(missing))
for m in missing[:20]:
    print("   *", m[:180])

print("\nRESULT:", "ALL KEY CHECKS PASS" if bad == 0 else "%d KEY CHECKS FAILED" % bad)
