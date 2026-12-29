# -*- coding: utf-8 -*-
"""
IMU2.m 的 Python 忠实复现 —— 验证论文第四章 表4.1-4.4
三种解算策略：S1 完全公式(Ω+潮汐) / S2 仅忽略公转(去潮汐) / S3 忽略自转+公转
三种运动模式：stationary / translation / rotation
"""
import numpy as np, json

# ---------- 月球参数 (与 IMU2.m 一致) ----------
a  = 1737400.0
f  = 0.00121
e2 = f*(2-f)
Omega = 2.6617e-6
g0 = 1.625
GM = 3.986004418e14
Rext = 3.844e8

lat0 = np.radians(0.0); lon0 = np.radians(0.0); h0 = 50.0
dt = 0.01; T = 600.0; N = int(round(T/dt))
time = np.arange(N)*dt

def euler2quat(roll, pitch, yaw):
    cr,sr = np.cos(roll/2), np.sin(roll/2)
    cp,sp = np.cos(pitch/2), np.sin(pitch/2)
    cy,sy = np.cos(yaw/2), np.sin(yaw/2)
    return np.array([cr*cp*cy+sr*sp*sy, sr*cp*cy-cr*sp*sy,
                     cr*sp*cy+sr*cp*sy, cr*cp*sy-sr*sp*cy])

def quat2dcm(q):
    q0,q1,q2,q3 = q
    return np.array([
        [q0*q0+q1*q1-q2*q2-q3*q3, 2*(q1*q2-q0*q3),     2*(q1*q3+q0*q2)],
        [2*(q1*q2+q0*q3),         q0*q0-q1*q1+q2*q2-q3*q3, 2*(q2*q3-q0*q1)],
        [2*(q1*q3-q0*q2),         2*(q2*q3+q0*q1),     q0*q0-q1*q1-q2*q2+q3*q3]])

def quatmul(q1,q2):
    a0,a1,a2,a3 = q1; b0,b1,b2,b3 = q2
    return np.array([a0*b0-a1*b1-a2*b2-a3*b3, a0*b1+a1*b0+a2*b3-a3*b2,
                     a0*b2-a1*b3+a2*b0+a3*b1, a0*b3+a1*b2-a2*b1+a3*b0])

def smallAngleQuat(dth):
    th = np.linalg.norm(dth)
    if th < 1e-8:
        dq = np.concatenate([[1.0], 0.5*dth])
    else:
        u = dth/th
        dq = np.concatenate([[np.cos(th/2)], u*np.sin(th/2)])
    return dq/np.linalg.norm(dq)

def cross(A, v):
    return np.cross(A, v)

def run_mode(mode):
    # ---------- 运动模式参数 ----------
    if mode == 'stationary':
        a0 = np.array([0.,0.,0.]); w0 = np.array([0.,0.,0.]); v0 = np.array([0.,0.,0.])
    elif mode == 'translation':
        a0 = np.array([10.,0.,0.]); w0 = np.array([0.,0.,0.]); v0 = np.array([0.,0.,0.])
    elif mode == 'rotation':
        a0 = np.array([0.,0.,0.]); w0 = np.array([0.,0.,0.1]); v0 = np.array([10.,0.,0.])
    rot_radius = 100.0

    # 初始条件
    lat_t = np.zeros(N); lon_t = np.zeros(N); h_t = np.zeros(N)
    lat_e = np.zeros(N); lon_e = np.zeros(N); h_e = np.zeros(N)
    lat_e2 = np.zeros(N); lon_e2 = np.zeros(N); h_e2 = np.zeros(N)
    lat_t[0]=lat0; lon_t[0]=lon0; h_t[0]=h0
    lat_e[0]=lat0; lon_e[0]=lon0; h_e[0]=h0
    lat_e2[0]=lat0; lon_e2[0]=lon0; h_e2[0]=h0
    vel_t = np.zeros((N,3)); vel_e = np.zeros((N,3)); vel_e2 = np.zeros((N,3))
    vel_t[0]=v0; vel_e[0]=v0; vel_e2[0]=v0
    q_t = np.zeros((N,4)); q_e = np.zeros((N,4)); q_e2 = np.zeros((N,4))
    q_t[0]=euler2quat(0,0,0); q_e[0]=q_t[0]; q_e2[0]=q_t[0]
    f_b = np.zeros((N,3)); w_ib = np.zeros((N,3))
    yaw_t = np.zeros(N)
    yaw_t[0] = np.arctan2(v0[1],v0[0]) if np.linalg.norm(v0)>0 else 0.0

    omega_rot = w0[2]
    if abs(omega_rot) < 1e-12:
        theta0 = 0.0
    else:
        denom = omega_rot*rot_radius
        theta0 = np.arctan2(-v0[0]/denom, v0[1]/denom)

    R_ext = np.array([Rext,0.,0.]); e_ext = R_ext/np.linalg.norm(R_ext)

    # ---------- 真值 + IMU ----------
    for k in range(1, N):
        t = time[k]
        if mode == 'stationary':
            vel_t[k] = vel_t[k-1]; yaw_t[k] = yaw_t[k-1]
        elif mode == 'translation':
            vel_t[k] = vel_t[k-1] + a0*dt
            yaw_t[k] = np.arctan2(vel_t[k,1], vel_t[k,0]) if np.linalg.norm(vel_t[k])>1e-12 else yaw_t[k-1]
        elif mode == 'rotation':
            theta = theta0 + omega_rot*t
            r_rel = np.array([rot_radius*np.cos(theta), rot_radius*np.sin(theta), 0.])
            vel_t[k] = np.array([-omega_rot*rot_radius*np.sin(theta),
                                  omega_rot*rot_radius*np.cos(theta), 0.])
            yaw_t[k] = np.arctan2(vel_t[k,1], vel_t[k,0]) if np.linalg.norm(vel_t[k])>1e-12 else yaw_t[k-1]
        acc_nav = (vel_t[k]-vel_t[k-1])/dt
        q_t[k] = euler2quat(0,0,yaw_t[k]); Cb2n = quat2dcm(q_t[k]); Cn2b = Cb2n.T

        latk = lat_t[k-1]; hk = h_t[k-1]
        sl = np.sin(latk)
        RM = a*(1-e2)/(1-e2*sl*sl)**1.5; RN = a/np.sqrt(1-e2*sl*sl)
        w_ie_n = Omega*np.array([np.cos(latk), 0., -np.sin(latk)])
        w_en_n = np.array([ vel_t[k,1]/(RN+hk), -vel_t[k,0]/(RM+hk),
                           -vel_t[k,1]*np.tan(latk)/(RN+hk)])
        w_in_n = w_ie_n + w_en_n

        latc, lonc, hc = lat_t[k-1], lon_t[k-1], h_t[k-1]
        Nphi = a/np.sqrt(1-e2*np.sin(latc)**2)
        x = (Nphi+hc)*np.cos(latc)*np.cos(lonc)
        y = (Nphi+hc)*np.cos(latc)*np.sin(lonc)
        z = (Nphi*(1-e2)+hc)*np.sin(latc)
        r_base = np.array([x,y,z])
        r_local = (np.array([rot_radius*np.cos(theta0+omega_rot*t),
                             rot_radius*np.sin(theta0+omega_rot*t), 0.])
                   if mode=='rotation' else np.zeros(3))
        cl, sl_ = np.cos(latc), np.sin(latc); co, so = np.cos(lonc), np.sin(lonc)
        C_e2n = np.array([[-sl_*co, -sl_*so,  cl],
                          [-so,      co,     0.],
                          [-cl*co,  -cl*so, -sl_]])
        r_point = r_base + C_e2n.T @ r_local
        a_tide_ecef = (GM/np.linalg.norm(R_ext)**3)*(3*np.dot(e_ext,r_point)*e_ext - r_point)
        a_tide_ned = C_e2n @ a_tide_ecef

        g_n = np.array([0.,0.,g0])
        cor = cross(2*w_ie_n + w_en_n, vel_t[k])
        acc_eff = acc_nav - g_n + cor - a_tide_ned
        f_b[k] = Cn2b @ acc_eff
        yaw_dot = (yaw_t[k]-yaw_t[k-1])/dt
        w_nb_b = np.array([0.,0.,yaw_dot])
        w_ib[k] = w_nb_b + Cn2b @ w_in_n

        vN,vE,vD = vel_t[k]
        lat_t[k] = lat_t[k-1] + vN/(RM+hk)*dt
        lon_t[k] = lon_t[k-1] + vE/((RN+hk)*np.cos(latk))*dt
        h_t[k]   = h_t[k-1] - vD*dt

    # ---------- S2: 保留 Ω, 去潮汐 ----------
    for k in range(1, N):
        latk = lat_e[k-1]; hk = h_e[k-1]
        sl = np.sin(latk)
        RM = a*(1-e2)/(1-e2*sl*sl)**1.5; RN = a/np.sqrt(1-e2*sl*sl)
        w_ie_n = Omega*np.array([np.cos(latk),0.,-np.sin(latk)])
        w_en_n = np.array([ vel_e[k-1,1]/(RN+hk), -vel_e[k-1,0]/(RM+hk),
                           -vel_e[k-1,1]*np.tan(latk)/(RN+hk)])
        w_in_n = w_ie_n + w_en_n
        Cb2n_e = quat2dcm(q_e[k-1]); Cn2b_e = Cb2n_e.T
        w_nb = w_ib[k] - Cn2b_e@w_in_n
        q_e[k] = quatmul(q_e[k-1], smallAngleQuat(w_nb*dt)); q_e[k]/=np.linalg.norm(q_e[k])
        Cb2n_e = quat2dcm(q_e[k])
        g_n = np.array([0.,0.,g0])
        vdot = Cb2n_e@f_b[k] + g_n - cross(2*w_ie_n+w_en_n, vel_e[k-1])
        vel_e[k] = vel_e[k-1] + vdot*dt
        vN,vE,vD = vel_e[k]
        lat_e[k] = lat_e[k-1] + vN/(RM+hk)*dt
        lon_e[k] = lon_e[k-1] + vE/((RN+hk)*np.cos(latk))*dt
        h_e[k]   = h_e[k-1] - vD*dt

    # ---------- S3: 去自转+潮汐 ----------
    for k in range(1, N):
        q_e2[k] = quatmul(q_e2[k-1], smallAngleQuat(w_ib[k]*dt)); q_e2[k]/=np.linalg.norm(q_e2[k])
        Cb2n_e2 = quat2dcm(q_e2[k])
        g_n = np.array([0.,0.,g0])
        vdot = Cb2n_e2@f_b[k] + g_n
        vel_e2[k] = vel_e2[k-1] + vdot*dt
        latk = lat_e2[k-1]; hk = h_e2[k-1]
        sl = np.sin(latk)
        RM = a*(1-e2)/(1-e2*sl*sl)**1.5; RN = a/np.sqrt(1-e2*sl*sl)
        vN,vE,vD = vel_e2[k]
        lat_e2[k] = lat_e2[k-1] + vN/(RM+hk)*dt
        lon_e2[k] = lon_e2[k-1] + vE/((RN+hk)*np.cos(latk))*dt
        h_e2[k]   = h_e2[k-1] - vD*dt

    # ---------- S1: 完全公式 (保留 Ω + 潮汐补偿) ----------
    # 与 S2 同结构, 但速度更新中把 a_tide 加回 (用真值潮汐在 n 系投影重算)
    lat_e1 = np.zeros(N); lon_e1 = np.zeros(N); h_e1 = np.zeros(N)
    vel_e1 = np.zeros((N,3)); q_e1 = np.zeros((N,4))
    lat_e1[0]=lat0; lon_e1[0]=lon0; h_e1[0]=h0; vel_e1[0]=v0; q_e1[0]=euler2quat(0,0,0)
    for k in range(1, N):
        t = time[k]
        latk = lat_e1[k-1]; hk = h_e1[k-1]
        sl = np.sin(latk)
        RM = a*(1-e2)/(1-e2*sl*sl)**1.5; RN = a/np.sqrt(1-e2*sl*sl)
        w_ie_n = Omega*np.array([np.cos(latk),0.,-np.sin(latk)])
        w_en_n = np.array([ vel_e1[k-1,1]/(RN+hk), -vel_e1[k-1,0]/(RM+hk),
                           -vel_e1[k-1,1]*np.tan(latk)/(RN+hk)])
        w_in_n = w_ie_n + w_en_n
        Cb2n_e = quat2dcm(q_e1[k-1]); Cn2b_e = Cb2n_e.T
        w_nb = w_ib[k] - Cn2b_e@w_in_n
        q_e1[k] = quatmul(q_e1[k-1], smallAngleQuat(w_nb*dt)); q_e1[k]/=np.linalg.norm(q_e1[k])
        Cb2n_e = quat2dcm(q_e1[k])
        # 潮汐补偿: 用当前估计位置重算 (与真值生成同公式)
        latc, lonc, hc = lat_e1[k-1], lon_e1[k-1], h_e1[k-1]
        Nphi = a/np.sqrt(1-e2*np.sin(latc)**2)
        x = (Nphi+hc)*np.cos(latc)*np.cos(lonc)
        y = (Nphi+hc)*np.cos(latc)*np.sin(lonc)
        z = (Nphi*(1-e2)+hc)*np.sin(latc)
        r_base = np.array([x,y,z])
        r_local = (np.array([rot_radius*np.cos(theta0+omega_rot*t),
                             rot_radius*np.sin(theta0+omega_rot*t), 0.])
                   if mode=='rotation' else np.zeros(3))
        cl, sl_ = np.cos(latc), np.sin(latc); co, so = np.cos(lonc), np.sin(lonc)
        C_e2n = np.array([[-sl_*co, -sl_*so,  cl],
                          [-so,      co,     0.],
                          [-cl*co,  -cl*so, -sl_]])
        r_point = r_base + C_e2n.T @ r_local
        a_tide_ecef = (GM/np.linalg.norm(R_ext)**3)*(3*np.dot(e_ext,r_point)*e_ext - r_point)
        a_tide_ned = C_e2n @ a_tide_ecef
        g_n = np.array([0.,0.,g0])
        vdot = Cb2n_e@f_b[k] + g_n - cross(2*w_ie_n+w_en_n, vel_e1[k-1]) + a_tide_ned
        vel_e1[k] = vel_e1[k-1] + vdot*dt
        vN,vE,vD = vel_e1[k]
        lat_e1[k] = lat_e1[k-1] + vN/(RM+hk)*dt
        lon_e1[k] = lon_e1[k-1] + vE/((RN+hk)*np.cos(latk))*dt
        h_e1[k]   = h_e1[k-1] - vD*dt

    # ---------- 误差 ----------
    def to_local(lat_arr, lon_arr, h_arr):
        sl0 = np.sin(lat0)
        RM0 = a*(1-e2)/(1-e2*sl0**2)**1.5; RN0 = a/np.sqrt(1-e2*sl0**2)
        n = (lat_arr-lat_t[0])*(RM0+h0); e = (lon_arr-lon_t[0])*(RN0+h0)*np.cos(lat0); d = h_arr-h_t[0]
        return np.stack([n,e,d],axis=1)
    globals()[f"traj_{mode}"] = {
        "true": to_local(lat_t,lon_t,h_t),
        "S1":   to_local(lat_e1,lon_e1,h_e1),
        "S2":   to_local(lat_e,lon_e,h_e),
        "S3":   to_local(lat_e2,lon_e2,h_e2)}
    P_t = to_local(lat_t,lon_t,h_t)
    def err(P_e): return np.linalg.norm(P_e-P_t, axis=1)
    e1 = err(to_local(lat_e1,lon_e1,h_e1))
    e2s= err(to_local(lat_e,lon_e,h_e))
    e3 = err(to_local(lat_e2,lon_e2,h_e2))
    return {"S1_full": float(e1[-1]), "S2_no_tide": float(e2s[-1]),
            "S3_no_rot_no_tide": float(e3[-1]),
            "S1_curve": e1[::100], "S2_curve": e2s[::100], "S3_curve": e3[::100]}

out = {}
for mode in ["stationary","translation","rotation"]:
    r = run_mode(mode)
    out[mode] = {k:v for k,v in r.items() if not k.endswith("curve")}
    print(mode, json.dumps(out[mode], indent=None))
    out[mode+"_curves"] = {k: v.tolist() for k,v in r.items() if k.endswith("curve")}

with open("moon_sim_result.json","w") as fp:
    json.dump(out, fp)
np.savez_compressed("moon_sim_trajs.npz",
    **{f"{m}_{k}": v for m in ["stationary","translation","rotation"]
       for k,v in traj_m.__class__.__mro__ and []} if False else
    {f"{m}_{k}": globals()[f"traj_{m}"][k] for m in ["stationary","translation","rotation"]
       for k in ["true","S1","S2","S3"]})
print("saved moon_sim_result.json + moon_sim_trajs.npz")
