# -*- coding: utf-8 -*-
"""重绘图4.7: 圆周运动模式 IMU 原始输出 (修正 yaw 卷绕导致的 -628 rad/s 假尖刺)"""
import numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
plt.rcParams["font.sans-serif"] = ["SimHei", "Microsoft YaHei"]
plt.rcParams["axes.unicode_minus"] = False

# ---- 月球参数/圆周运动真值 (与 IMU2.m / moon_sim.py 一致) ----
a  = 1737400.0; f = 0.00121; e2 = f*(2-f)
Omega = 2.6617e-6; g0 = 1.625
GM = 3.986004418e14; Rext = 3.844e8
h0 = 50.0; dt = 0.01; N = 60001
time = np.arange(N)*dt
rot_radius = 100.0; omega_rot = 0.1

def euler2quat(r,p,y):
    cr,sr = np.cos(r/2),np.sin(r/2); cp,sp = np.cos(p/2),np.sin(p/2)
    cy,sy = np.cos(y/2),np.sin(y/2)
    return np.array([cr*cp*cy+sr*sp*sy, sr*cp*cy-cr*sp*sy, cr*sp*cy+sr*cp*sy, cr*cp*sy-sr*sp*cy])
def quat2dcm(q):
    q0,q1,q2,q3 = q
    return np.array([[q0*q0+q1*q1-q2*q2-q3*q3, 2*(q1*q2-q0*q3), 2*(q1*q3+q0*q2)],
                     [2*(q1*q2+q0*q3), q0*q0-q1*q1+q2*q2-q3*q3, 2*(q2*q3-q0*q1)],
                     [2*(q1*q3-q0*q2), 2*(q2*q3+q0*q1), q0*q0-q1*q1-q2*q2+q3*q3]])

lat0 = lon0 = 0.0
v0 = np.array([10.0,0.,0.])
denom = omega_rot*rot_radius
theta0 = np.arctan2(-v0[0]/denom, v0[1]/denom)
lat_t = np.zeros(N); lon_t = np.zeros(N); h_t = np.zeros(N)
h_t[0] = h0
vel_t = np.zeros((N,3)); vel_t[0] = v0
yaw_t = np.zeros(N); f_b = np.zeros((N,3)); w_ib = np.zeros((N,3))
R_ext = np.array([Rext,0.,0.])

for k in range(1,N):
    t = time[k]
    theta = theta0 + omega_rot*t
    r_rel = np.array([rot_radius*np.cos(theta), rot_radius*np.sin(theta), 0.])
    vel_t[k] = np.array([-omega_rot*rot_radius*np.sin(theta), omega_rot*rot_radius*np.cos(theta), 0.])
    yaw_t[k] = np.arctan2(vel_t[k,1], vel_t[k,0])
    acc_nav = (vel_t[k]-vel_t[k-1])/dt
    q = euler2quat(0,0,yaw_t[k]); Cb2n = quat2dcm(q); Cn2b = Cb2n.T
    latk, hk = lat_t[k-1], h_t[k-1]
    sl = np.sin(latk)
    RM = a*(1-e2)/(1-e2*sl*sl)**1.5; RN = a/np.sqrt(1-e2*sl*sl)
    w_ie_n = Omega*np.array([np.cos(latk),0.,-np.sin(latk)])
    w_en_n = np.array([vel_t[k,1]/(RN+hk), -vel_t[k,0]/(RM+hk), -vel_t[k,1]*np.tan(latk)/(RN+hk)])
    w_in_n = w_ie_n + w_en_n
    latc, lonc, hc = latk, lon_t[k-1], hk
    Nphi = a/np.sqrt(1-e2*np.sin(latc)**2)
    x = (Nphi+hc)*np.cos(latc)*np.cos(lonc); y = (Nphi+hc)*np.cos(latc)*np.sin(lonc)
    zz = (Nphi*(1-e2)+hc)*np.sin(latc)
    r_base = np.array([x,y,zz])
    r_local = np.array([rot_radius*np.cos(theta), rot_radius*np.sin(theta), 0.])
    cl, sl_, co, so = np.cos(latc), np.sin(latc), np.cos(lonc), np.sin(lonc)
    C_e2n = np.array([[-sl_*co,-sl_*so,cl],[-so,co,0.],[-cl*co,-cl*so,-sl_]])
    r_point = r_base + C_e2n.T @ r_local
    a_tide = (GM/np.linalg.norm(R_ext)**3)*(3*np.dot(R_ext/np.linalg.norm(R_ext), r_point)*(R_ext/np.linalg.norm(R_ext)) - r_point)
    a_tide_ned = C_e2n @ a_tide
    g_n = np.array([0.,0.,g0])
    cor = np.cross(2*w_ie_n + w_en_n, vel_t[k])
    f_b[k] = Cn2b @ (acc_nav - g_n + cor - a_tide_ned)
    # 关键修正: 用解卷绕后的航向差分求 yaw_dot (原 MATLAB 脚本在 yaw 过 ±π 时产生 -628 rad/s 假尖刺)
    yaw_u = np.arctan2(np.sin(yaw_t[k]), np.cos(yaw_t[k]))
    if k >= 2:
        dyaw = yaw_u - np.arctan2(np.sin(yaw_t[k-1]), np.cos(yaw_t[k-1]))
        dyaw = (dyaw + np.pi) % (2*np.pi) - np.pi   # 解卷绕
        yaw_dot = dyaw/dt
    else:
        yaw_dot = 0.0
    w_nb_b = np.array([0.,0.,yaw_dot])
    w_ib[k] = w_nb_b + Cn2b @ w_in_n
    vN,vE,vD = vel_t[k]
    lat_t[k] = lat_t[k-1] + vN/(RM+hk)*dt
    lon_t[k] = lon_t[k-1] + vE/((RN+hk)*np.cos(latk))*dt
    h_t[k]   = h_t[k-1] - vD*dt

fig, (ax1, ax2) = plt.subplots(2,1, figsize=(8.3,6.3), dpi=120)
ax1.plot(time, f_b[:,0], label="$f_N$"); ax1.plot(time, f_b[:,1], label="$f_E$"); ax1.plot(time, f_b[:,2], label="$f_D$")
ax1.grid(True, ls=":", lw=0.7); ax1.set_xlabel("t (s)"); ax1.set_ylabel("$f_b$ (m/s$^2$)")
ax1.legend(loc="upper right", fontsize=10, ncol=3); ax1.set_title("加速度计输出（机体）", fontsize=13)
ax2.plot(time, w_ib[:,0], label="$\\omega_x$"); ax2.plot(time, w_ib[:,1], label="$\\omega_y$"); ax2.plot(time, w_ib[:,2], label="$\\omega_z$")
ax2.grid(True, ls=":", lw=0.7); ax2.set_xlabel("t (s)"); ax2.set_ylabel("$\\omega$ (rad/s)")
ax2.legend(loc="upper right", fontsize=10, ncol=3); ax2.set_title("陀螺输出（机体）", fontsize=13)
fig.tight_layout(pad=1.2)
out = r"<LOCAL_PATH>"
fig.savefig(out, dpi=120, facecolor="white")
plt.close(fig)
print("saved", out, "| w_ib max abs:", np.abs(w_ib).max())
