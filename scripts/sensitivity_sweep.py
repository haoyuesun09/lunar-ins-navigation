# -*- coding: utf-8 -*-
"""图5-7 灵敏度扫描重跑: σpos 扫描 + 更新率扫描 (复用 §5.2 的 5 状态 EKF 配置)"""
import numpy as np, json
from lunar_fusion_sim import make_trajectory, euler2dcm_yawpitch, G0, FS, DT, SPEED

OBS_STD_BASE = 0.4

def run_eskf_only(T, BA, BG, ND_A, ND_G, seed, obs_hz, obs_std):
    rng = np.random.default_rng(seed)
    t, pos, vel, yaw = make_trajectory(T)
    N = len(t)
    Cb2n = np.zeros((N,3,3))
    for i in range(N): Cb2n[i] = euler2dcm_yawpitch(yaw[i])
    acc_n = np.gradient(vel, DT, axis=0)
    g_n = np.array([0,0,G0])
    Cn2b = np.transpose(Cb2n,(0,2,1))
    f_b = np.zeros((N,3)); w_b = np.zeros((N,3))
    for i in range(N):
        f_b[i] = Cn2b[i] @ (acc_n[i] - g_n)
        w_b[i] = [0,0,(yaw[min(i+1,N-1)]-yaw[max(i-1,0)])/(2*DT)]
    ba = rng.normal(size=3); ba = ba/np.linalg.norm(ba)*BA
    bg = rng.normal(size=3); bg = bg/np.linalg.norm(bg)*BG
    gyro = w_b + bg + rng.normal(size=(N,3))*ND_G*np.sqrt(FS)
    acc  = f_b + ba + rng.normal(size=(N,3))*ND_A*np.sqrt(FS)

    C = Cb2n[0].copy(); v = np.zeros(3); p = pos[0].copy()
    P = np.zeros((5,5))
    P[0:2,0:2] = np.eye(2)*1e-4; P[2:4,2:4] = np.eye(2)*1e-4
    P[4,4] = np.radians(0.5)**2
    Qc = np.zeros((5,5))
    Qc[2:4,2:4] = np.eye(2)*(ND_A**2/DT); Qc[4,4] = ND_G**2/DT
    R = np.eye(2)*(obs_std**2)
    H = np.zeros((2,5)); H[0:2,0:2] = np.eye(2)
    next_obs = 0.0
    err = np.zeros(N)
    for i in range(N):
        err[i] = np.linalg.norm(p[:2]-pos[i,:2])
        w = gyro[i]; f = acc[i]
        C = C @ (np.eye(3) + (np.array([[0,-w[2],w[1]],[w[2],0,-w[0]],[-w[1],w[0],0]])*DT))
        U,_,V = np.linalg.svd(C); C = U@V
        f_h = (C@f)[:2]
        a_n = C @ f + g_n
        v = v + a_n*DT
        p = p + v*DT
        F = np.zeros((5,5))
        F[0:2,2:4] = np.eye(2)
        F[2:4,4] = [-f_h[1], f_h[0]]
        Phi = np.eye(5) + F*DT
        P = Phi@P@Phi.T + Qc*DT
        if t[i] >= next_obs:
            next_obs += 1.0/obs_hz
            r = pos[i,:2] - p[:2]
            S = H@P@H.T + R
            K = P@H.T@np.linalg.inv(S)
            dx = K@r
            p[:2] += dx[0:2]; v[:2] += dx[2:4]
            dpsi = dx[4]
            cd, sd = np.cos(dpsi), np.sin(dpsi)
            Rz = np.array([[cd,-sd,0],[sd,cd,0],[0,0,1]])
            C = Rz.T @ C
            U,_,V = np.linalg.svd(C); C = U@V
            I5 = np.eye(5); I5[0:2,0:2]-=np.eye(2); I5[2:4,2:4]-=np.eye(2); I5[4,4]-=1
            P = (np.eye(5)-K@H)@P@(np.eye(5)-K@H).T + K@R@K.T
    return float(np.sqrt(np.mean(err**2)))

ND_A = 100e-6*9.81; ND_G = np.radians(0.008)
BA_A = 1e-3*9.81; BG_A = np.radians(1.0/3600.0)

res = {"noise_sweep": {}, "rate_sweep": {}}
for sp in [0.1, 0.2, 0.4, 1.0, 2.0]:
    rms = run_eskf_only(900.0, BA_A, BG_A, ND_A, ND_G, 100+int(sp*10), 10.0, sp)
    res["noise_sweep"][sp] = rms
    print(f"sigma_pos={sp}: fusion RMS {rms:.4f} m", flush=True)
for hz in [1, 2, 5, 10, 20, 50, 100]:
    rms = run_eskf_only(900.0, BA_A, BG_A, ND_A, ND_G, 200+hz, float(hz), 0.4)
    res["rate_sweep"][hz] = rms
    print(f"rate={hz} Hz: fusion RMS {rms:.4f} m", flush=True)
with open("sensitivity_result.json","w") as f: json.dump(res,f,indent=2)
print("saved sensitivity_result.json")
