# -*- coding: utf-8 -*-
"""
EuRoC Vicon Room 真实 IMU（ADIS16448）+ 真值 验证论文递推方程与发散律
====================================================================
论文对象：《月面捷联惯导递推公式及误差预算》第三章递推方程 (3.1)-(3.13)、
第五章发散律 ½·b_a·t² 与 (g/6)·ε·t³、重对齐准则 (5.6)。

本脚本把同一套方程结构搬到地球参数（ω_ie = 7.2921150e-5 rad/s、g ≈ 9.81、
无月球自转项、无潮汐项），用 EuRoC 的真实 IMU 数据 + Leica/Vicon 真值跑纯惯导：

  E1  原始 IMU，不做任何补偿        → 发散时程（预期秒级失控）
  E2  仅补陀螺零偏                  → 加计零偏 t² 律的干净测量
  E3  陀螺 + 加计零偏都补           → 噪声驱动的误差地板（VRW + ARW 泄漏）
  E4  一致性核查：静态段恢复重力矢量与地球自转角速度；真值 vs Vicon 交叉核对

导航系取当地 ENU（天向由静态段比力测得，即"陀螺罗经"式初始对准，
水平轴可任取——局部水平系的偏航不影响任何力学量）。
数据：Desktop/vicon_room1/{V1_01_easy,V1_02_medium,V1_03_difficult}.zip
"""
import zipfile
import numpy as np
import os
import json

ROOT = r"<LOCAL_PATH>"
SEQS = ["V1_01_easy", "V1_02_medium", "V1_03_difficult"]

# ---- 地球常数（已知量，不估计） ----
OMEGA_E = 7.2921150e-5          # 地球自转角速度 rad/s
LAT_DEG = 47.39                 # 苏黎世 ASL 大楼（Vicon Room 所在地）纬度
G_SOMIGLIANA = 9.8102           # Somigliana 正常重力 @47.39°

R_E = 6371000.0                 # 地球平均半径（球近似，与论文对月球的做法一致）
R_M = R_E                       # 子午曲率半径（球近似）
R_N = R_E


# ==================== 数据加载 ====================
def load_csv_from_zip(z, name):
    lines = z.read(name).decode().strip().splitlines()
    return np.array([l.split(",") for l in lines[1:]], float)


def load_seq(seq):
    z = zipfile.ZipFile(os.path.join(ROOT, seq, seq + ".zip"))
    imu = load_csv_from_zip(z, "mav0/imu0/data.csv")            # t[ns], w(3), a(3)
    gt = load_csv_from_zip(z, "mav0/state_groundtruth_estimate0/data.csv")
    vic = load_csv_from_zip(z, "mav0/vicon0/data.csv")          # t[ns], p(3), q(4)
    yaml_txt = z.read("mav0/imu0/sensor.yaml").decode()
    z.close()
    imu_t = imu[:, 0] / 1e9
    gt_t = gt[:, 0] / 1e9
    vic_t = vic[:, 0] / 1e9
    return dict(seq=seq, imu=imu, imu_t=imu_t, gt=gt, gt_t=gt_t,
                vic=vic, vic_t=vic_t, yaml=yaml_txt)


# ==================== 四元数工具 ====================
def quat2dcm(q):
    """q=[w,x,y,z]，返回 C 使得 v_out = C @ v_in（q 表示从 in 系到 out 系的旋转）"""
    w, x, y, z = q
    return np.array([
        [1 - 2 * (y * y + z * z), 2 * (x * y - w * z), 2 * (x * z + w * y)],
        [2 * (x * y + w * z), 1 - 2 * (x * x + z * z), 2 * (y * z - w * x)],
        [2 * (x * z - w * y), 2 * (y * z + w * x), 1 - 2 * (x * x + y * y)]])


def quat_mul(a, b):
    aw, ax, ay, az = a
    bw, bx, by, bz = b
    return np.array([
        aw * bw - ax * bx - ay * by - az * bz,
        aw * bx + ax * bw + ay * bz - az * by,
        aw * by - ax * bz + ay * bw + az * bx,
        aw * bz + ax * by - ay * bx + az * bw])


def rotvec2quat(phi):
    n = np.linalg.norm(phi)
    if n < 1e-14:
        return np.array([1.0, 0.0, 0.0, 0.0])
    s = np.sin(n / 2) / n
    return np.array([np.cos(n / 2), phi[0] * s, phi[1] * s, phi[2] * s])


def quat_angle(q):
    """四元数转角（0..pi）"""
    return 2 * np.arccos(min(1.0, abs(q[0])))


def interp_gt(gt, gt_t, t):
    """把真值各列插值到 IMU 时刻"""
    out = np.empty((len(t), gt.shape[1] - 1))
    for j in range(1, gt.shape[1]):
        out[:, j - 1] = np.interp(t, gt_t, gt[:, j])
    return out


# ==================== 初始对准 + 纯惯导递推 ====================
def align_and_run(d, comp="both", verbose=False):
    """
    comp: 'none' 不补偿 | 'gyro' 仅补陀螺零偏 | 'both' 陀螺+加计都补
    返回误差时程字典
    """
    imu, imu_t, gt, gt_t = d["imu"], d["imu_t"], d["gt"], d["gt_t"]
    gt_i = interp_gt(gt, gt_t, imu_t)          # p(3) q(4) v(3) bw(3) ba(3)
    p_gt, q_gt, v_gt = gt_i[:, 0:3], gt_i[:, 3:7], gt_i[:, 7:10]
    bw_gt, ba_gt = gt_i[:, 10:13], gt_i[:, 13:16]

    # ---- 真值零偏是否恒定 ----
    bw_const = np.ptp(bw_gt, axis=0).max()
    ba_const = np.ptp(ba_gt, axis=0).max()

    # ---- 静态段（真值速度 < 0.05 m/s）----
    spd = np.linalg.norm(np.gradient(gt[:, 1:4], gt_t, axis=0), axis=1)
    static_gt = spd < 0.05
    idx = np.clip(np.searchsorted(gt_t, imu_t), 0, len(gt_t) - 1)
    static = static_gt[idx]

    # ---- 陀螺罗经式对准：静态段比力均值 → 重力方向与大小 ----
    # 注意：比力从体系转到 R 系用 C_b^R（不是其转置）
    f = imu[:, 4:7] - ba_gt                     # 去掉真值加计零偏
    acc_R = np.einsum("kij,kj->ki",
                      np.array([quat2dcm(q_gt[k]) for k in np.where(static)[0]]),
                      f[static])                # 比力投到 R 系（b→R）
    # 静态机体比力 = -g（沿天向），故天向 = 比力均值方向
    up = acc_R.mean(axis=0)
    g_meas = np.linalg.norm(up)
    up = up / g_meas
    # 静态段实测噪声：必须在体系内测（R 系散差主要来自真值姿态噪声，会污染结果）
    noise_a = f[static].std(axis=0)
    noise_w = (imu[static, 1:4] - bw_gt[static]).std(axis=0)

    # 水平轴：取 R 系 x 轴在水平面的投影（局部水平系偏航不影响任何力学量）
    ex = np.array([1.0, 0.0, 0.0])
    east = ex - np.dot(ex, up) * up
    east /= np.linalg.norm(east)
    north = np.cross(up, east)                  # ENU 右手正交：N = U × E
    M = np.vstack([east, north, up])            # v^n = M @ v^R

    # ---- 初始状态（第一个 IMU 样本处）----
    p0 = p_gt[0].copy()
    Cbn0 = M @ quat2dcm(q_gt[0])
    # dcm → quaternion（Shepperd）
    def dcm2quat(C):
        tr = np.trace(C)
        if tr > 0:
            S = np.sqrt(tr + 1.0) * 2
            w = 0.25 * S
            x = (C[2, 1] - C[1, 2]) / S
            y = (C[0, 2] - C[2, 0]) / S
            z = (C[1, 0] - C[0, 1]) / S
        elif C[0, 0] > C[1, 1] and C[0, 0] > C[2, 2]:
            S = np.sqrt(1.0 + C[0, 0] - C[1, 1] - C[2, 2]) * 2
            w = (C[2, 1] - C[1, 2]) / S
            x = 0.25 * S
            y = (C[0, 1] + C[1, 0]) / S
            z = (C[0, 2] + C[2, 0]) / S
        elif C[1, 1] > C[2, 2]:
            S = np.sqrt(1.0 + C[1, 1] - C[0, 0] - C[2, 2]) * 2
            w = (C[0, 2] - C[2, 0]) / S
            x = (C[0, 1] + C[1, 0]) / S
            y = 0.25 * S
            z = (C[1, 2] + C[2, 1]) / S
        else:
            S = np.sqrt(1.0 + C[2, 2] - C[0, 0] - C[1, 1]) * 2
            w = (C[1, 0] - C[0, 1]) / S
            x = (C[0, 2] + C[2, 0]) / S
            y = (C[1, 2] + C[2, 1]) / S
            z = 0.25 * S
        q = np.array([w, x, y, z])
        return q / np.linalg.norm(q)
    q = dcm2quat(Cbn0)
    v = M @ v_gt[0]
    pR = p0.copy()
    L = np.radians(LAT_DEG)
    h = 0.0
    cosL, sinL, tanL = np.cos(L), np.sin(L), np.tan(L)
    w_ie = np.array([0.0, OMEGA_E * cosL, OMEGA_E * sinL])
    g_n = np.array([0.0, 0.0, -G_SOMIGLIANA])     # ENU：重力沿天向为负

    N = len(imu)
    err_p = np.zeros(N)
    err_att = np.zeros(N)
    err_v = np.zeros(N)
    Cnb_list = np.zeros((N, 3, 3))

    for k in range(N - 1):
        dt = imu_t[k + 1] - imu_t[k]
        w_k = imu[k, 1:4].copy()
        f_k = imu[k, 4:7].copy()
        if comp in ("gyro", "both"):
            w_k = w_k - bw_gt[k]
        if comp in ("accel", "both"):
            f_k = f_k - ba_gt[k]

        Cbn = quat2dcm(q)
        Cnb_list[k] = Cbn.T
        # 运输率（论文式 3.5，ENU 分量）
        w_en = np.array([-v[1] / (R_M + h), v[0] / (R_N + h),
                         v[0] / (R_N + h) * tanL])
        w_in = w_ie + w_en
        # 姿态：陀螺输出减去导航系转动在体系的表示
        w_nb_b = w_k - Cbn.T @ w_in
        q = quat_mul(q, rotvec2quat(w_nb_b * dt))

        # 速度（论文式 3.6 的地球参数版：无自转项、无潮汐项）
        a_n = Cbn @ f_k + g_n - np.cross(2 * w_ie + w_en, v)
        v_new = v + a_n * dt
        pR = pR + M.T @ ((v + v_new) / 2 * dt)
        L = L + v[1] / (R_M + h) * dt
        h = h + v[2] * dt
        v = v_new
        cosL, sinL, tanL = np.cos(L), np.sin(L), np.tan(L)
        w_ie = np.array([0.0, OMEGA_E * cosL, OMEGA_E * sinL])

        # 与真值比较
        err_p[k + 1] = np.linalg.norm(pR - p_gt[k + 1])
        q_gt_n = dcm2quat(M @ quat2dcm(q_gt[k + 1]))
        q_err = quat_mul(np.array([q[0], -q[1], -q[2], -q[3]]), q_gt_n)
        err_att[k + 1] = quat_angle(q_err)
        err_v[k + 1] = np.linalg.norm(v - M @ v_gt[k + 1])

    return dict(err_p=err_p, err_att=err_att, err_v=err_v, t=imu_t - imu_t[0],
                g_meas=g_meas, up=up, bw_const=float(bw_const), ba_const=float(ba_const),
                n_static=int(static.sum()), dur=float(imu_t[-1] - imu_t[0]),
                noise_a=noise_a.tolist(), noise_w=noise_w.tolist(),
                bw_n0=(Cbn0 @ bw_gt[0]).tolist(), ba_n0=(Cbn0 @ ba_gt[0]).tolist(),
                bw=bw_gt[0], ba=ba_gt[0])


# ==================== E4a: 由数据恢复地球自转矢量 ====================
def recover_omega_ie(d):
    """gyro - b_w - C_R^b·ω_rb^R = C_R^b·ω_ie^R  →  最小二乘解 ω_ie^R"""
    imu, imu_t, gt, gt_t = d["imu"], d["imu_t"], d["gt"], d["gt_t"]
    gt_i = interp_gt(gt, gt_t, imu_t)
    bw = gt_i[:, 10:13]
    # 真值姿态角速度（R 系）由四元数差分得到
    q = gt_i[:, 3:7]
    qn = q / np.linalg.norm(q, axis=1, keepdims=True)
    qc = qn.copy()
    qc[:, 1:] *= -1.0                                          # 逐行共轭
    dq = quat_mul_vec(qn[1:], qc[:-1])                         # q_{k+1} ⊗ q_k*
    dt = np.diff(imu_t)
    omega_rb_R = 2 * dq[:, 1:] / dt[:, None]                   # R 系姿态角速度
    A_rows, y_rows = [], []
    step = 5                                                    # 抽样降低计算量
    for k in range(0, len(imu) - 1, step):
        C_bR = quat2dcm(qn[k])
        C_Rb = C_bR.T
        pred = (imu[k, 1:4] - bw[k]) - C_Rb @ omega_rb_R[k]
        A_rows.append(C_Rb)
        y_rows.append(pred)
    A = np.vstack(A_rows)
    y = np.concatenate(y_rows)
    sol, res, rank, sv = np.linalg.lstsq(A, y, rcond=None)
    resid = np.linalg.norm(A @ sol - y) / np.sqrt(len(y))
    return sol, resid


def quat_mul_vec(q, r):
    """批量四元数乘法：q、r 均为 (N,4) 数组，逐行相乘"""
    w = q[:, 0] * r[:, 0] - q[:, 1] * r[:, 1] - q[:, 2] * r[:, 2] - q[:, 3] * r[:, 3]
    x = q[:, 0] * r[:, 1] + q[:, 1] * r[:, 0] + q[:, 2] * r[:, 3] - q[:, 3] * r[:, 2]
    y = q[:, 0] * r[:, 2] - q[:, 1] * r[:, 3] + q[:, 2] * r[:, 0] + q[:, 3] * r[:, 1]
    z = q[:, 0] * r[:, 3] + q[:, 1] * r[:, 2] - q[:, 2] * r[:, 1] + q[:, 3] * r[:, 0]
    return np.stack([w, x, y, z], axis=1)


# ==================== E4b: 真值 vs Vicon 交叉核对 ====================
def gt_vs_vicon(d):
    t0 = max(d["gt_t"][0], d["vic_t"][0])
    t1 = min(d["gt_t"][-1], d["vic_t"][-1])
    tt = np.arange(t0, t1, 0.01)
    pg = np.stack([np.interp(tt, d["gt_t"], d["gt"][:, j]) for j in (1, 2, 3)], axis=1)
    pv = np.stack([np.interp(tt, d["vic_t"], d["vic"][:, j]) for j in (1, 2, 3)], axis=1)
    diff = np.linalg.norm(pg - pv, axis=1)
    return dict(rms=float(np.sqrt(np.mean(diff ** 2))), max=float(diff.max()),
                n=int(len(tt)))


# ==================== 主流程 ====================
def main():
    print("=" * 78)
    print("EuRoC 真实 IMU（ADIS16448）+ Leica/Vicon 真值 · 论文递推方程与发散律验证")
    print("=" * 78)
    all_out = {}
    for seq in SEQS:
        d = load_seq(seq)
        print(f"\n### {seq}  (时长 {d['imu_t'][-1]-d['imu_t'][0]:.1f} s, "
              f"IMU {len(d['imu'])} 点 @200Hz)")
        omega_hat, resid = recover_omega_ie(d)
        gvv = gt_vs_vicon(d)
        print(f"  [E4a] 由数据恢复的地球自转矢量 = {omega_hat}")
        print(f"        模长 = {np.linalg.norm(omega_hat):.4e} rad/s "
              f"(标称 {OMEGA_E:.4e})  拟合残差 rms = {resid:.2e} rad/s")
        print(f"  [E4b] 真值 vs Vicon 位置差: RMS = {gvv['rms']*100:.2f} cm, "
              f"max = {gvv['max']*100:.2f} cm")

        res = {}
        for comp in ("none", "accel", "gyro", "both"):
            r = align_and_run(d, comp=comp)
            res[comp] = r
            t = r["t"]
            ep = r["err_p"]
            print(f"  [{comp:>4}] 末端位置误差 = {ep[-1]:10.2f} m | "
                  f"末端姿态误差 = {np.degrees(r['err_att'][-1]):8.3f}° | "
                  f"末端速度误差 = {r['err_v'][-1]:8.3f} m/s")
        rb = res["both"]
        print(f"  [对准] 静态段恢复 |g| = {rb['g_meas']:.4f} m/s^2, "
              f"天向 up = {np.round(rb['up'], 5)} (R系z=(0,0,1)), "
              f"静态样本 {rb['n_static']}")
        print(f"  [对准] 实测静态噪声: 加计 σ_a = {np.round(rb['noise_a'], 5)} m/s^2, "
              f"陀螺 σ_w = {np.round(rb['noise_w'], 5)} rad/s")
        print(f"  [对准] 真值零偏沿程波动: Δb_w = {rb['bw_const']:.2e} rad/s, "
              f"Δb_a = {rb['ba_const']:.2e} m/s^2")
        all_out[seq] = dict(omega_hat=omega_hat.tolist(), omega_resid=float(resid),
                            gt_vs_vicon=gvv,
                            runs={k: dict(err_p=v["err_p"].tolist(),
                                          err_att=v["err_att"].tolist(),
                                          err_v=v["err_v"].tolist(),
                                          t=v["t"].tolist(),
                                          g_meas=float(v["g_meas"]),
                                          noise_a=v["noise_a"], noise_w=v["noise_w"],
                                          bw_n0=v["bw_n0"], ba_n0=v["ba_n0"],
                                          bw=v["bw"].tolist(), ba=v["ba"].tolist(),
                                          dur=v["dur"], n_static=v["n_static"])
                                  for k, v in res.items()})

    with open(os.path.join(os.path.dirname(os.path.abspath(__file__)),
                           "build", "euroc_results.json"), "w") as fh:
        json.dump(all_out, fh)
    print("\n结果已写入 build/euroc_results.json")


if __name__ == "__main__":
    main()
