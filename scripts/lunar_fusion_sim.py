# -*- coding: utf-8 -*-
"""
月面 rover INS+VO 融合仿真复算 —— 验证论文 5.2 / 5.3
- 完整三维捷联纯惯导（含重力泄漏, 月面 g0=1.625, 忽略月球自转——短时不影响量级）
- 5 状态 EKF (E/N 位置, E/N 速度, 航向) + VO 位置观测 (sigma=0.4 m, 10 Hz)
Config A: 1 mg / 1°/h, 900 s   (论文 5.2)
Config B: ADIS16470 13 µg / 8°/h + 噪声密度, 1800 s (论文 5.3)
"""
import numpy as np, json

G0 = 1.625
FS = 200.0
DT = 1.0/FS
OBS_HZ = 10.0
OBS_STD = 0.4
SPEED = 0.5

def skew(v):
    return np.array([[0,-v[2],v[1]],[v[2],0,-v[0]],[-v[1],v[0],0]])

def euler2dcm_yawpitch(yaw):
    """NED: body->nav, roll=pitch=0"""
    c,s = np.cos(yaw), np.sin(yaw)
    return np.array([[c,-s,0],[s,c,0],[0,0,1]])

def make_trajectory(T):
    """割草机折线: 直线段 60 m + 90°弧线转弯 (yaw rate 0.1 rad/s)"""
    N = int(T*FS)
    t = np.arange(N)*DT
    pos = np.zeros((N,3)); vel = np.zeros((N,3)); yaw = np.zeros(N)
    p = np.zeros(3); v = SPEED; psi = 0.0
    leg = 0
    dist_in_leg = 0.0
    for i in range(N):
        pos[i] = p; yaw[i] = psi
        vel[i] = [v*np.cos(psi), v*np.sin(psi), 0]
        # 直线 60 m 后转弯 90°（弧线, 角速度 0.1 rad/s → 转弯用时 π/0.1/2 s）
        if leg % 2 == 0:
            if dist_in_leg < 60.0:
                p = p + vel[i]*DT; dist_in_leg += v*DT
            else:
                leg += 1; dist_in_leg = 0.0
        else:
            psi = psi + 0.1*DT
            if psi >= (np.pi/2)*(1+leg//2):
                leg += 1; dist_in_leg = 0.0
            p = p + np.array([v*np.cos(psi), v*np.sin(psi), 0])*DT
    return t, pos, vel, yaw

def run_config(name, T, BA, BG, ND_A, ND_G, seed):
    rng = np.random.default_rng(seed)
    t, pos, vel, yaw = make_trajectory(T)
    N = len(t)
    Cb2n = np.zeros((N,3,3))
    for i in range(N): Cb2n[i] = euler2dcm_yawpitch(yaw[i])
    # 真值比力/角速度
    acc_n = np.gradient(vel, DT, axis=0)
    g_n = np.array([0,0,G0])   # NED: 重力向下为 +z
    f_b = np.zeros((N,3)); w_b = np.zeros((N,3))
    Cn2b = np.transpose(Cb2n,(0,2,1))
    for i in range(N):
        f_b[i] = Cn2b[i] @ (acc_n[i] - g_n)
        w_b[i] = [0,0, (yaw[min(i+1,N-1)]-yaw[max(i-1,0)])/(2*DT)]
    ba = rng.normal(size=3); ba = ba/np.linalg.norm(ba)*BA
    bg = rng.normal(size=3); bg = bg/np.linalg.norm(bg)*BG
    if name == "B":
        bg = np.array([BG, 0.0, 0.0])   # 零偏取满横滚轴: 与 5.1 解析假设(零偏完全投影到倾斜)一致
    gyro = w_b + bg + rng.normal(size=(N,3))*ND_G*np.sqrt(FS)
    acc  = f_b + ba + rng.normal(size=(N,3))*ND_A*np.sqrt(FS)

    # ---------- 完整三维捷联纯惯导 ----------
    C = Cb2n[0].copy(); v = np.zeros(3); p = pos[0].copy()
    pure_pos = np.zeros((N,3))
    for i in range(N):
        pure_pos[i] = p
        w = gyro[i]; f = acc[i]
        C = C @ (np.eye(3) + skew(w*DT))
        U,_,V = np.linalg.svd(C); C = U@V
        a_n = C @ f + g_n           # NED: +g0 down
        v = v + a_n*DT
        p = p + v*DT
    err_pure = np.linalg.norm(pure_pos[:,:2]-pos[:,:2], axis=1)

    # ---------- 5 状态 EKF 融合 (基于同一捷联 nominal) ----------
    C = Cb2n[0].copy(); v = np.zeros(3); p = pos[0].copy()
    fus_pos = np.zeros((N,3))
    P = np.zeros((5,5))
    P[0:2,0:2] = np.eye(2)*1e-4; P[2:4,2:4] = np.eye(2)*1e-4
    P[4,4] = np.radians(0.5)**2
    Qc = np.zeros((5,5))
    Qc[2:4,2:4] = np.eye(2)*(ND_A**2/DT)      # 加计噪声 -> δv_dot
    Qc[4,4] = ND_G**2/DT                       # 陀螺噪声 -> δψ_dot
    R = np.eye(2)*(OBS_STD**2)
    H = np.zeros((2,5)); H[0:2,0:2] = np.eye(2)
    next_obs = 0.0
    for i in range(N):
        fus_pos[i] = p
        w = gyro[i]; f = acc[i]
        C = C @ (np.eye(3) + skew(w*DT))
        U,_,V = np.linalg.svd(C); C = U@V
        f_h = (C@f)[:2]                 # 水平比力 (nav)
        a_n = C @ f + g_n
        v = v + a_n*DT
        p = p + v*DT
        # 5 状态误差动态 (δp, δv, δψ)
        F = np.zeros((5,5))
        F[0:2,2:4] = np.eye(2)
        c, s = np.cos(yaw[i]), np.sin(yaw[i])
        # δv_dot = dC2(ψ)/dψ · f_h · δψ = C2(ψ) J f_h^b δψ; 用 nav 系比力垂直轴叉乘近似:
        # 平面内: ∂f_n/∂ψ = [−f_nE; f_nN] → 列向量 [−f_n[1], f_n[0]]
        F[2:4,4] = [-f_h[1], f_h[0]]
        Phi = np.eye(5) + F*DT
        P = Phi@P@Phi.T + Qc*DT
        if t[i] >= next_obs:
            next_obs += 1.0/OBS_HZ
            r = pos[i,:2] - p[:2]
            S = H@P@H.T + R
            K = P@H.T@np.linalg.inv(S)
            dx = K@r
            p[:2] += dx[0:2]; v[:2] += dx[2:4]
            dpsi = dx[4]
            # 把 δψ 注入三维姿态 (绕 D 轴)
            C = euler2dcm_yawpitch(np.arctan2(C[1,0], C[0,0]) - dpsi) @ np.diag([1,1,1]) if False else C
            # 直接旋转当前 C 的水平部分
            cd, sd = np.cos(dpsi), np.sin(dpsi)
            Rz = np.array([[cd,-sd,0],[sd,cd,0],[0,0,1]])
            C = Rz.T @ C   # 校正航向误差 (nav 系左乘 -δψ)
            U,_,V = np.linalg.svd(C); C = U@V
            I5 = np.eye(5); I5[0:2,0:2]-=np.eye(2); I5[2:4,2:4]-=np.eye(2); I5[4,4]-=1
            P = (np.eye(5)-K@H)@P@(np.eye(5)-K@H).T + K@R@K.T
    err_fus = np.linalg.norm(fus_pos[:,:2]-pos[:,:2], axis=1)

    res = {"config": name, "T": T,
           "checkpoints": {}}
    for tc in ([60,300,600,900] if name=="A" else [60,300,600,1800]):
        j = min(int(tc*FS), N-1)
        res["checkpoints"][tc] = {"pure_m": float(err_pure[j]), "fusion_m": float(err_fus[j])}
    res["rms_pure"] = float(np.sqrt(np.mean(err_pure**2)))
    res["rms_fusion"] = float(np.sqrt(np.mean(err_fus**2)))
    res["bg"] = bg.tolist(); res["ba"] = ba.tolist()
    return res, (t, err_pure, err_fus, pos, pure_pos, fus_pos)

out = {}
for name, T, BA, BG, NDA, NDG, seed in [
    ("A", 900.0, 1e-3*9.81, np.radians(1.0/3600.0), 100e-6*9.81, np.radians(0.008), 7),
]:
    r, curves = run_config(name, T, BA, BG, NDA, NDG, seed)
    out[name] = r
    t, ep, ef, pos_t, pure_pos, fus_pos = curves
    np.savez_compressed(f"lunar_curves_{name}.npz", t=t, err_pure=ep, err_fusion=ef,
                        pos=pos_t, pure=pure_pos, fusion=fus_pos)
    print(name, json.dumps(r, indent=1))
with open("lunar_fusion_result.json","w") as f: json.dump(out,f,indent=2)
print("saved lunar_fusion_result.json")
