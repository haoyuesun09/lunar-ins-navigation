# -*- coding: utf-8 -*-
"""重绘图2.1 v2: 地月关系示意图 (α=6.68°, 潮汐锁定)"""
import numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Circle, Arc, FancyArrowPatch

plt.rcParams["font.sans-serif"] = ["SimHei", "Microsoft YaHei"]
plt.rcParams["axes.unicode_minus"] = False

fig, ax = plt.subplots(figsize=(12.4, 6.8), dpi=120)

E = np.array([9.0, 0.0]); M = np.array([0.0, 0.0])
a_orb, b_orb = 9.0, 2.7

# 月球公转轨道 (白道面, 虚线椭圆, 过月球所在点)
th = np.linspace(0, 2*np.pi, 400)
ax.plot(E[0]+a_orb*np.cos(th), b_orb*np.sin(th), "--", color="#888888", lw=1.3)
ax.text(E[0]-3.2, -b_orb-0.62, "月球公转轨道（白道面）", fontsize=12.5, color="#666666")

# 地月连线
ax.plot([M[0], E[0]], [M[1], M[1]], "k-", lw=1.6)
ax.text(4.5, 0.18, "地月连线", ha="center", fontsize=13)

# 地球与月球
ax.add_patch(Circle(E, 1.15, color="#4d94db", ec="#2a6bb0", lw=1.5, zorder=3))
ax.text(E[0], E[1]-1.72, "地球", ha="center", fontsize=15, color="#1a4d80")
ax.add_patch(Circle(M, 0.45, color="#e8d44d", ec="#b8a413", lw=1.5, zorder=4))

# 轨道面法线(蓝虚线, 铅垂) 与 自转轴(黑实线, 倾斜 alpha)
alpha = np.radians(6.68)
Ln = 3.1
ax.plot([M[0], M[0]], [M[1]-1.1, M[1]+Ln], "b--", lw=1.5, alpha=0.85)
ax.text(M[0]-0.25, M[1]+Ln-0.15, "轨道面法线", fontsize=12.5, color="b", ha="right")
ax.plot([M[0]-1.3*np.sin(alpha), M[0]+(Ln-0.4)*np.sin(alpha)],
        [M[1]-1.3*np.cos(alpha), M[1]+(Ln-0.4)*np.cos(alpha)], "k-", lw=2.4)
ax.text(M[0]+(Ln-0.4)*np.sin(alpha)+0.14, M[1]+(Ln-0.4)*np.cos(alpha)+0.12,
        "自转轴", fontsize=13)

# 夹角弧线 + 标注 (放在法线左侧, 避让公转箭头)
ra = 2.1
ax.add_patch(Arc(M, 2*ra, 2*ra, angle=0, theta1=90-np.degrees(alpha), theta2=90,
                 color="red", lw=1.8))
am = np.radians(90 - np.degrees(alpha)/2)
ax.text(M[0]+ra*0.62*np.cos(am)-1.9, M[1]+ra*0.62*np.sin(am)+0.1,
        r"$\alpha$ = 6.68°", fontsize=14, color="red")

# 自转方向箭头 (绕月球本体上缘)
arr = FancyArrowPatch((M[0]-0.72, M[1]+0.28), (M[0]+0.66, M[1]+0.34),
                      connectionstyle="arc3,rad=-0.55", arrowstyle="-|>",
                      mutation_scale=16, lw=1.6, color="darkgreen")
ax.add_patch(arr)
ax.text(M[0]-2.05, M[1]+0.62, "自转方向", fontsize=12, color="darkgreen")

# 公转方向箭头 (轨道顶部, 顺轨道指向 -x)
p1 = (E[0]+0.9, b_orb+0.02); p2 = (E[0]-0.6, b_orb*np.sqrt(1-(0.6/a_orb)**2)+0.02)
arr2 = FancyArrowPatch(p1, p2, arrowstyle="-|>", mutation_scale=17,
                       lw=1.7, color="#555555")
ax.add_patch(arr2)
ax.text(E[0]+0.15, b_orb+0.32, "公转方向", fontsize=12, color="#555555")

# 潮汐锁定注释
ax.text(4.5, -2.1, "潮汐锁定：自转周期 = 公转周期，月球始终以同一面朝向地球",
        fontsize=12.5, color="#333333", ha="center",
        bbox=dict(boxstyle="round,pad=0.45", fc="#fffbe6", ec="#c8b400", lw=1.0))

# 月球标注
ax.text(M[0]-0.85, M[1]-0.95, "月球", fontsize=15, color="#7a6a00")

ax.text(-3.1, -3.35, "示意图（未按比例）", fontsize=11, color="#999999")
ax.set_xlim(-3.4, 12.2); ax.set_ylim(-3.7, 3.9)
ax.set_aspect("equal"); ax.axis("off")
fig.tight_layout(pad=0.4)
out = r"<LOCAL_PATH>"
fig.savefig(out, dpi=120, facecolor="white")
plt.close(fig)
print("saved", out)
