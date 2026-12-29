# -*- coding: utf-8 -*-
"""
NCLT 2012-01-08 复算管线 v2 —— 验证论文表 5.5
流程与论文 5.4.2 一致：
  1) 以 NCLT ground-truth 轨迹为运动真值，微分得到"真实 IMU 测量"(比力+角速度)
     - 水平速度 Savitzky-Golay 平滑后微分；垂向加速度按刚体地面置 0
     - 姿态: AHRS roll/pitch + 速度航向/AHRS 融合 yaw, 均平滑
  2) 注入 MS-25 量级 MEMS 零偏 (|b_g|=0.0051 rad/s, |b_a|=0.011 m/s^2) 与白噪声
  3) 纯惯导捷联递推  vs  15 状态 ESKF + 10 Hz 位置观测 (sigma=0.3 m)
"""
import numpy as np, pandas as pd, json, time as _time
from scipy.signal import savgol_filter

import sys
SEED = int(sys.argv[1]) if len(sys.argv)>1 else 20250913
RNG = np.random.default_rng(SEED)

BG = 0.0051
BA = 0.011
GYRO_ND = np.radians(0.038)
ACC_ND  = 1.0e-3 * 9.81
G0 = 9.81
FS = 100.0
DT = 1.0 / FS
OBS_HZ = 10.0
OBS_STD = 0.3
T_END = 3600.0
CHECKPOINTS = [60, 300, 600, 1800, 3600]

def skew(v):
    return np.array([[0,-v[2],v[1]],[v[2],0,-v[0]],[-v[1],v[0],0]])

# ---------------- 1. 加载真值 ----------------
print("loading groundtruth ...")
gt = pd.read_csv(r"<LOCAL_PATH>", header=None,
                 names=["t","x","y","z","vx","vy","vz"], dtype=str)
for c in gt.columns: gt[c] = pd.to_numeric(gt[c], errors="coerce")
gt = gt.dropna(subset=["t"]).reset_index(drop=True)
for c in ["x","y","z","vx","vy","vz"]:
    gt[c] = gt[c].interpolate(limit_direction="both")
t0abs = gt["t"].iloc[0]
gt["t"] = (gt["t"] - t0abs) / 1e6

eu = pd.read_csv(r"nclt\2012-01-08\ms25_euler.csv", header=None, names=["t","r","p","y"], dtype=str)
for c in eu.columns: eu[c] = pd.to_numeric(eu[c], errors="coerce")
eu = eu.dropna(subset=["t"]).reset_index(drop=True)
for c in ["r","p","y"]: eu[c] = eu[c].interpolate(limit_direction="both")
eu["t"] = (eu["t"] - t0abs) / 1e6
eu = eu.sort_values("t").reset_index(drop=True)

N = int(T_END * FS) + 1
tg = np.arange(N) * DT

# 垂直通道: NCLT GT 的 z/vel_z 噪声大, rover 在刚体地面 -> 平滑 z 作为真值剖面
# 评估/观测参考: 25 s 强平滑轨迹 (消除 GT 自身高频抖动, 与论文"真值-合成"设定自洽)
pos = np.stack([savgol_filter(np.interp(tg, gt.t.values, gt[c].values), 2501, 3)
                for c in ["x","y","z"]], axis=1)

# 与评估参考完全自洽: 速度/加速度均由参考轨迹微分得到 (v6)
vel_h = np.gradient(pos[:, :2], DT, axis=0)
acc_h = np.gradient(vel_h, DT, axis=0)
acc_n = np.stack([acc_h[:,0], acc_h[:,1], np.zeros(N)], axis=1)  # 垂向加速度=0

# 姿态: AHRS roll/pitch (重力基准) + yaw (速度航向为主, 慢速段 AHRS 对齐补偿)
roll  = savgol_filter(np.interp(tg, eu.t.values, eu.r.values), 501, 2)
pitch = savgol_filter(np.interp(tg, eu.t.values, eu.p.values), 501, 2)
yaw_a = np.interp(tg, eu.t.values, eu.y.values)
spd = np.linalg.norm(vel_h, axis=1)
yaw_v = np.zeros(N); last = 0.0
for i in range(N):
    if spd[i] > 0.3:
        last = np.arctan2(vel_h[i,1], vel_h[i,0])
    yaw_v[i] = last
yaw_v = np.unwrap(yaw_v)
yaw_au = np.unwrap(yaw_a)
d0 = yaw_au - yaw_v
d0 -= np.round(d0/(2*np.pi))*2*np.pi
d0s = savgol_filter(d0, 501, 3)
yaw = yaw_v + d0s
yaw = savgol_filter(yaw, 101, 2)
print("truth prepared. N =", N)

# ---------------- 2. 四元数/DCM -> 角速度、比力 ----------------
def euler2dcm(r, p, y):
    cr,sr,cp,sp,cy,sy = np.cos(r),np.sin(r),np.cos(p),np.sin(p),np.cos(y),np.sin(y)
    return np.array([
        [cy*cp, cy*sp*sr - sy*cr, cy*sp*cr + sy*sr],
        [sy*cp, sy*sp*sr + cy*cr, sy*sp*cr - cy*sr],
        [-sp,   cp*sr,            cp*cr]])

def dcm2quat(C):
    tr = C[0,0]+C[1,1]+C[2,2]
    if tr > 0:
        s = np.sqrt(tr+1.0)*2; q = np.array([0.25*s,(C[2,1]-C[1,2])/s,(C[0,2]-C[2,0])/s,(C[1,0]-C[0,1])/s])
    elif C[0,0] > C[1,1] and C[0,0] > C[2,2]:
        s = np.sqrt(1.0+C[0,0]-C[1,1]-C[2,2])*2; q = np.array([(C[2,1]-C[1,2])/s,0.25*s,(C[0,1]+C[1,0])/s,(C[0,2]+C[2,0])/s])
    elif C[1,1] > C[2,2]:
        s = np.sqrt(1.0+C[1,1]-C[0,0]-C[2,2])*2; q = np.array([(C[0,2]-C[2,0])/s,(C[0,1]+C[1,0])/s,0.25*s,(C[1,2]+C[2,1])/s])
    else:
        s = np.sqrt(1.0+C[2,2]-C[0,0]-C[1,1])*2; q = np.array([(C[1,0]-C[0,1])/s,(C[0,2]+C[2,0])/s,(C[1,2]+C[2,1])/s,0.25*s])
    return q/np.linalg.norm(q)

def qmul(a,b):
    w1,x1,y1,z1=a; w2,x2,y2,z2=b
    return np.array([w1*w2-x1*x2-y1*y2-z1*z2, w1*x2+x1*w2+y1*z2-z1*y2,
                     w1*y2-x1*z2+y1*w2+z1*x2, w1*z2+x1*y2-y1*x2+z1*w2])
def qconj(a): return np.array([a[0],-a[1],-a[2],-a[3]])

Cb2n = np.zeros((N,3,3)); q = np.zeros((N,4))
for i in range(N):
    Cb2n[i] = euler2dcm(roll[i], pitch[i], yaw[i])
    q[i] = dcm2quat(Cb2n[i])

omega_nb_b = np.zeros((N,3))
for i in range(1,N):
    dq = qmul(qconj(q[i-1]), q[i])       # body-frame increment
    if dq[0] < 0: dq = -dq
    ang = 2*np.arccos(np.clip(dq[0],-1,1))
    s = np.linalg.norm(dq[1:])
    if s > 1e-12 and ang > 1e-12:
        omega_nb_b[i] = (ang/DT)*(dq[1:]/s)

Cn2b = np.transpose(Cb2n,(0,2,1))
g_n = np.array([0,0,-G0])                 # ENU: 重力向下
f_b = np.zeros((N,3))
for i in range(N):
    f_b[i] = Cn2b[i] @ (acc_n[i] - g_n)   # 垂向自动给出 +g 支撑比力
print("truth IMU derived. f_b std per axis:", f_b.std(axis=0), " omega std:", omega_nb_b.std(axis=0))
# 残余高频噪声估计: 与 2 s Savitzky-Golay 参考之差
w_ref = f_b - savgol_filter(f_b, 501, 2, axis=0)
sig_fa = (w_ref**2).mean(axis=0)          # per-axis variance
w_ref_o = omega_nb_b - savgol_filter(omega_nb_b, 501, 2, axis=0)
sig_wg = (w_ref_o**2).mean(axis=0)
print("truth IMU residual HF noise: accel", np.sqrt(sig_fa), " gyro", np.sqrt(sig_wg))

# ---------------- 3. 注入器件误差 ----------------
bg_vec = RNG.normal(size=3); bg_vec = bg_vec/np.linalg.norm(bg_vec)*BG
ba_vec = RNG.normal(size=3); ba_vec = ba_vec/np.linalg.norm(ba_vec)*BA
gyro = omega_nb_b[1:] + bg_vec + RNG.normal(size=(N-1,3))*GYRO_ND/np.sqrt(DT)
acc  = f_b[1:] + ba_vec + RNG.normal(size=(N-1,3))*ACC_ND/np.sqrt(DT)
M = N-1

# ---------------- 4. 纯惯导 ----------------
print("pure INS integration ...")
t1 = _time.time()
ins_pos = np.zeros((M,3))
pos_e = pos[0].copy(); vel_e = np.zeros(3); Cest = Cb2n[0].copy()
for i in range(M):
    w = gyro[i]; f = acc[i]
    Cest = Cest @ (np.eye(3) + skew(w*DT))
    U,_,V = np.linalg.svd(Cest); Cest = U@V
    vel_e = vel_e + (Cest@f - np.array([0,0,G0]))*DT   # ENU
    pos_e = pos_e + vel_e*DT
    ins_pos[i] = pos_e
print("  done in %.1f s" % (_time.time()-t1))
err_pure = np.linalg.norm(ins_pos - pos[1:], axis=1)

# ---------------- 5. 15 状态 ESKF ----------------
print("ESKF fusion ...")
t1 = _time.time()
x = pos[0].copy(); v = np.zeros(3); C = Cb2n[0].copy()
bg_hat = np.zeros(3); ba_hat = np.zeros(3)
P = np.zeros((15,15))
P[0:3,0:3] = np.eye(3)*1e-4; P[3:6,3:6] = np.eye(3)*1e-4
P[6:9,6:9] = np.eye(3)*np.radians(1.0)**2
P[9:12,9:12] = np.eye(3)*(0.05**2); P[12:15,12:15] = np.eye(3)*(0.05**2)
Qc = np.zeros((15,15))
Qc[6:9,6:9] = np.diag(GYRO_ND**2 + sig_wg)/DT
Qc[3:6,3:6] = np.diag(ACC_ND**2 + sig_fa)/DT
Qc[9:12,9:12] = np.eye(3)*(1e-8*DT); Qc[12:15,12:15] = np.eye(3)*(1e-8*DT)
R = np.eye(3)*(OBS_STD**2)
H = np.zeros((3,15)); H[0:3,0:3] = np.eye(3)
esk_pos = np.zeros((M,3))
next_obs = 0.0
for i in range(M):
    tnow = tg[i+1]
    wm = gyro[i] - bg_hat; fm = acc[i] - ba_hat
    Cnew = C @ (np.eye(3) + skew(wm*DT))
    U,_,V = np.linalg.svd(Cnew); Cnew = U@V
    fn = C @ fm
    gvec = np.array([0,0,-G0])
    vnew = v + (fn + gvec)*DT
    xnew = x + v*DT + 0.5*(fn + gvec)*DT*DT
    A = np.zeros((15,15))
    A[0:3,3:6] = np.eye(3)
    A[3:6,6:9] = -C @ skew(fm)
    A[3:6,12:15] = C
    A[6:9,9:12] = np.eye(3)
    Phi = np.eye(15) + A*DT
    P = Phi@P@Phi.T + Qc*DT
    C = Cnew; v = vnew; x = xnew
    if not (np.isfinite(C).all() and np.isfinite(x).all() and np.isfinite(P).all()):
        raise RuntimeError(f"non-finite at i={i}")
    if tnow >= next_obs:
        next_obs += 1.0/OBS_HZ
        r = pos[i+1] - x
        S = H@P@H.T + R
        K = P@H.T@np.linalg.inv(S)
        dx = K@r
        x = x + dx[0:3]; v = v + dx[3:6]
        dth = dx[6:9]; dbg = dx[9:12]; dba = dx[12:15]
        C = C @ (np.eye(3) - skew(dth))
        U,_,V = np.linalg.svd(C); C = U@V
        bg_hat += dbg; ba_hat += dba
        P = (np.eye(15)-K@H)@P@(np.eye(15)-K@H).T + K@R@K.T
    esk_pos[i] = x
print("  done in %.1f s" % (_time.time()-t1))
err_fus = np.linalg.norm(esk_pos - pos[1:], axis=1)

# ---------------- 6. 汇总 ----------------
res = {"session":"2012-01-08","duration_s":float(tg[-1]),
       "path_km":float(np.nansum(np.linalg.norm(np.diff(pos,axis=0),axis=1))/1000),
       "bg_injected":bg_vec.tolist(),"ba_injected":ba_vec.tolist(),"checkpoints":{}}
for tc in CHECKPOINTS:
    j = int(tc*FS)-1
    if j < M:
        res["checkpoints"][tc] = {"pure_ins_err_m": float(err_pure[j]),
                                  "fusion_err_m": float(err_fus[j])}
jj = min(int(3600*FS), M)
res["rms_pure_3600"] = float(np.sqrt(np.mean(err_pure[:jj]**2)))
res["rms_fusion_3600"] = float(np.sqrt(np.mean(err_fus[:jj]**2)))
res["seed"]=SEED
with open(f"nclt_result_{SEED}.json","w") as f: json.dump(res,f,indent=2)
print(json.dumps(res, indent=2))
np.savez_compressed(f"nclt_curves_{SEED}.npz", t=tg[1:], err_pure=err_pure, err_fusion=err_fus,
                    truth=pos[1:], ins=ins_pos, esk=esk_pos)
print("saved")
