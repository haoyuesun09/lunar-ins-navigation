# -*- coding: utf-8 -*-
"""抽取论文 PDF 正文为纯文本，供通读/拆解使用。"""
import sys, io, os
sys.stdout = io.TextIOWrapper(sys.stdout.buffer, encoding='utf-8', errors='replace')

import pymupdf

PDF = r"<LOCAL_PATH> Thoughts\05-IMU_navigation\月面捷联惯导_修订版_v3.pdf"
OUT = r"<LOCAL_PATH>"

doc = pymupdf.open(PDF)
parts = []
for i, page in enumerate(doc):
    t = page.get_text("text")
    parts.append("\n===== [PDF PAGE %d] =====\n" % (i + 1) + t)

txt = "\n".join(parts)
with open(OUT, "w", encoding="utf-8") as f:
    f.write(txt)

print("pages:", doc.page_count)
print("chars:", len(txt))
print("saved:", OUT)
