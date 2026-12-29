# -*- coding: utf-8 -*-
"""补测：58.9 m 残差的 NED 方向分解 + 三种策略对取样约定的敏感性。"""
import sys, io, math
sys.stdout = io.TextIOWrapper(sys.stdout.buffer, encoding='utf-8', errors='replace')
import numpy as np
import importlib.util

spec = importlib.util.spec_from_file_location(
    "vt", r"<LOCAL_PATH>")

# 只取核心函数，不执行模块主体（避开其 stdout 重包裹）
src = open(r"<LOCAL_PATH>",
           encoding='utf-8').read()
src = "import numpy as np\n" + src.split("import numpy as np", 1)[1].split("# ================= 实验 1")[0]
ns = {'np': np, 'math': math}
exec(compile(src, "vt_core", "exec"), ns)
simulate = ns['simulate']; llh2ned2ecef = ns['llh2ned2ecef']


def decompose(lat_t, lat_e, h_t, h_e):
    """把 ECEF 位置差投影到末端当地 NED。"""
    C = np.array([
        [-math.sin(lat_t), 0.0,  math.cos(lat_t)],
        [0.0,              1.0,  0.0],
        [-math.cos(lat_t), 0.0, -math.sin(lat_t)],
    ])
    p_t = llh2ned2ecef(lat_t, 0.0, h_t, np.zeros(3))
    p_e = llh2ned2ecef(lat_e, 0.0, h_e, np.zeros(3))
    d = p_e - p_t
    return C @ d, np.linalg.norm(d)


print("=" * 78)
print("A. 平动模式末端残差的 NED 分解（dt=0.01, T=600s）")
print("=" * 78)
for est in ['no_tide', 'full']:
    e, lt, le, vt, ve = simulate('translation', est)
    # 重算末端高度：用 simulate 内部同样的积分不可得，改用末步速度反推已内含在 lat 序列外的高度
    # 这里直接用返回序列的 lat 与 lat0，h 由公式给出（translation 模式 vD 由残差产生，需单独取）
    # 简化：只分解水平分量
    d_h = None
    # 手动重跑一遍取 h —— 用 simulate 的返回值不够，改为解析：translation 模式真值 h 恒为 50
    d, n = decompose(lt[-1], le[-1], 50.0, 50.0)
    print(f"  {est:9s} 欧氏误差(论文口径) = {e:9.4f} m")
    print(f"           水平(N,E) 残差     = ({d[0]:8.3f}, {d[1]:8.3f}) m   模长 = {math.hypot(d[0],d[1]):8.3f} m")

print()
print("=" * 78)
print("B. 三种策略对「真值端/解算端速度取样约定」的敏感性")
print("=" * 78)
for est in ['no_rot_no_tide', 'no_tide', 'full']:
    row = []
    for tc in ['new', 'old']:
        e, *_ = simulate('translation', est, truth_coriolis_velocity=tc)
        row.append(e)
    print(f"  {est:16s}  真值端 v(new) → {row[0]:12.6g} m   |   真值端 v(old) → {row[1]:12.6g} m")

print()
print("=" * 78)
print("C. no_tide 残差的步长收敛性")
print("=" * 78)
for dt in [0.02, 0.01, 0.005, 0.0025, 0.001]:
    e, *_ = simulate('translation', 'no_tide', dt=dt)
    print(f"  dt={dt:7.4f}   no_tide 残差 = {e:10.4f} m")

print()
print("=" * 78)
print("D. 静止/圆周模式对取样约定的敏感性（对照组，应同样归零）")
print("=" * 78)
for mode in ['stationary', 'rotation']:
    for est in ['no_tide', 'full']:
        row = []
        for tc in ['new', 'old']:
            e, *_ = simulate(mode, est, truth_coriolis_velocity=tc)
            row.append(e)
        print(f"  {mode:12s} {est:9s}  v(new) → {row[0]:12.6g} m   |   v(old) → {row[1]:12.6g} m")
