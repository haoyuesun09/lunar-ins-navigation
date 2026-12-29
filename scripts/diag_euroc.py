# -*- coding: utf-8 -*-
"""EuRoC 诊断：四元数约定 / IMU-GT 时间对齐 / 比力一致性 / 静态重力估计"""
import zipfile, numpy as np, os

ROOT = r"<LOCAL_PATH>"
SEQ = "V1_01_easy"

def load(z, name):
    lines = z.read(name).decode().strip().splitlines()
    return np.array([l.split(",") for l in lines[1:]], float)

z = zipfile.ZipFile(os.path.join(ROOT, SEQ, SEQ + ".zip"))
imu = load(z, "mav0/imu0/data.csv")
gt  = load(z, "mav0/state_groundtruth_estimate0/data.csv")
z.close()
imu_t = imu[:,0]/1e9; gt_t = gt[:,0]/1e9

def quat2dcm(q):
    w,x,y,z = q
    return np.array([
        [1-2*(y*y+z*z), 2*(x*y-w*z), 2*(x*z+w*y)],
        [2*(x*y+w*z), 1-2*(x*x+z*z), 2*(y*z-w*x)],
        [2*(x*z-w*y), 2*(y*z+w*x), 1-2*(x*x+y*y)]])

# ---- D6: 四元数约定检验 ----
# 静态时 f^b ≈ 9.81 * (C_b^R 的第三行)   [比力 = -g^R = (0,0,+9.81) 投到体系]
spd_gt = np.linalg.norm(np.gradient(gt[:,1:4], gt_t, axis=0), axis=1)
static_gt = spd_gt < 0.05
ks = np.where(static_gt)[0][:200]
ba = gt[0,14:17]
print("=== D6 四元数约定检验（静态段） ===")
for k in ks[:3]:
    q = gt[k,4:8]; q = q/np.linalg.norm(q)
    C_bR = quat2dcm(q)                    # 约定1: v^R = q v^S
    C_bR_T = C_bR.T                        # 约定2: v^R = q* v^S
    f = imu[np.searchsorted(imu_t, gt_t[k]), 4:7] - ba
    print(f"  k={k}  f^b = {f}")
    print(f"    约定1 第三行 = {9.81*C_bR[2,:]}   误差 = {np.linalg.norm(f-9.81*C_bR[2,:]):.4f}")
    print(f"    约定2 第三行 = {9.81*C_bR_T[2,:]}   误差 = {np.linalg.norm(f-9.81*C_bR_T[2,:]):.4f}")

# 全静态段统计
e1, e2 = [], []
for k in ks:
    q = gt[k,4:8]; q = q/np.linalg.norm(q)
    C = quat2dcm(q)
    f = imu[np.searchsorted(imu_t, gt_t[k]), 4:7] - ba
    e1.append(np.linalg.norm(f - 9.81*C[2,:]))
    e2.append(np.linalg.norm(f - 9.81*C.T[2,:]))
print(f"  约定1 全程 RMS = {np.sqrt(np.mean(np.array(e1)**2)):.4f} m/s^2")
print(f"  约定2 全程 RMS = {np.sqrt(np.mean(np2:=np.array(e2)**2)):.4f} m/s^2")

# ---- D1: 时间对齐（IMU 与 GT 时间戳网格关系）----
print("\n=== D1 时间戳网格 ===")
print(f"  IMU[0]={imu_t[0]:.6f}  GT[0]={gt_t[0]:.6f}  差={gt_t[0]-imu_t[0]*1:.6f} s")
print(f"  GT[0]-IMU[0] = {gt_t[0]-imu_t[0]:.6f} s")
d_gt = np.diff(gt_t); d_imu = np.diff(imu_t)
print(f"  dt GT: median={np.median(d_gt)*1000:.3f} ms  max={d_gt.max()*1000:.3f} ms")
print(f"  dt IMU: median={np.median(d_imu)*1000:.3f} ms  max={d_imu.max()*1000:.3f} ms")
# GT 第 k 个样本对应哪个 IMU 索引
off = (gt_t[0]-imu_t[0])
print(f"  若恒定偏置 {off*1000:.1f} ms：GT[k] 应对齐 IMU[k+{off/np.median(d_imu):.2f}]")
# 检查偏置是否恒定：GT[k]-IMU[k] for k in range
idx = np.arange(len(gt))
dev = (gt_t - imu_t[np.clip(idx,0,len(imu_t)-1)])*1000
print(f"  GT[k]-IMU[k] 的前5个: {dev[:5]}, 后5个: {dev[-5:]} (ms)")

# ---- D3: 比力一致性（GT 微分加速度 vs IMU 比力，找最优时移）----
print("\n=== D3 比力一致性（含时移搜索） ===")
# 用约定1（若 D6 支持）
q = gt[:,4:8]; q = q/np.linalg.norm(q,axis=1,keepdims=True)
C_bR = np.array([quat2dcm(qq) for qq in q])          # (N,3,3)
v_R = gt[:,8:11]
g_R = np.array([0,0,-9.81])
# GT 侧：导航系比力 = C_bR^T ... 先算 R 系加速度 = dv/dt，再加重力
a_R = np.gradient(v_R, gt_t, axis=0) + g_R           # R 系"比力"= 非引力加速度
# 插值到 IMU 时刻
t = imu_t - imu_t[0]; tg = gt_t - gt_t[0]
a_R_i = np.stack([np.interp(t, tg, a_R[:,j]) for j in range(3)],axis=1)
C_i = np.stack([C_bR[np.clip(np.searchsorted(tg,tt),0,len(tg)-1)] for tt in t])
f_gt_b = np.einsum("kij,kj->ki", np.linalg.inv(C_i), a_R_i)   # R->b
f_imu = imu[:,4:7] - ba
res0 = f_imu - f_gt_b
print(f"  零时移残差 RMS = {np.sqrt(np.mean(np.sum(res0**2,axis=1))):.4f} m/s^2")
best = None
for shift_ms in range(-60, 61, 2):
    sh = shift_ms/1000.0
    fg = np.stack([np.interp(t+sh, tg, a_R[:,j]) for j in range(3)],axis=1)
    Cg = np.stack([C_bR[np.clip(np.searchsorted(tg,tt+sh),0,len(tg)-1)] for tt in t])
    fgt_b = np.einsum("kij,kj->ki", np.linalg.inv(Cg), fg)
    r = np.sqrt(np.mean(np.sum((f_imu-fgt_b)**2,axis=1)))
    if best is None or r < best[1]: best = (shift_ms, r)
print(f"  最优时移 = {best[0]} ms, 残差 RMS = {best[1]:.4f} m/s^2")

# ---- D4: 静态重力矢量 ----
ks_i = np.array([np.searchsorted(imu_t, gt_t[k]) for k in ks])
acc_R = np.einsum("kij,kj->ki", np.linalg.inv(C_bR[ks]), (imu[ks_i,4:7]-ba))
gvec = -acc_R.mean(axis=0)
print(f"\n=== D4 静态重力矢量（R系） ===\n  g_vec = {gvec}, |g| = {np.linalg.norm(gvec):.4f} m/s^2")
print(f"  R系z轴 = (0,0,1); up = {gvec/np.linalg.norm(gvec)}")
