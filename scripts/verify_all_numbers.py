# -*- coding: utf-8 -*-
"""全文数值独立复算：把论文里每一个可解析计算的数都用代码核一遍。"""
import sys, io, math
sys.stdout = io.TextIOWrapper(sys.stdout.buffer, encoding='utf-8', errors='replace')

G    = 6.674e-11
C_L  = 299792458.0
GM_E = 3.986004418e14
GM_M = 4.9028e12
M_E, M_M = 5.9722e24, 7.342e22
R_E, R_M = 6371e3, 1737.4e3
A_EM, E_ORB = 384399e3, 0.0549
T_ORB = 27.321661 * 86400
T_EYE = 365.25 * 86400

W_IE  = 7.292e-5
W_ROT = 2 * math.pi / T_ORB
W_EORB = 2 * math.pi / T_EYE
G0    = 1.625

fails, warns = [], []


def chk(name, got, want, tol=0.02, unit=''):
    rel = abs(got - want) / abs(want) if want else abs(got)
    ok = rel <= tol
    tag = 'PASS' if ok else 'FAIL'
    if not ok:
        fails.append(name)
    print(f"  [{tag}] {name:52s} 复算={got:14.6g}{unit:6s} 论文={want:14.6g}  偏差={rel*100:6.2f}%")


def note(msg):
    warns.append(msg)
    print(f"  [NOTE] {msg}")


print("=" * 100)
print("一、表 2.1 与 §2.2 角速度量级")
print("=" * 100)
chk("月球自转角速度 Ωrot (rad/s)",            W_ROT, 2.662e-6)
chk("地球自转角速度 ωie (rad/s)",              W_IE, 7.292e-5)
chk("地球公转角速度 (rad/s)",                  W_EORB, 1.991e-7)
chk("地球自转向心加速度 ω²R (m/s²)",           W_IE**2 * R_E, 0.034)
chk("月球自转向心加速度 ω²R (m/s²)",           W_ROT**2 * R_M, 1.2e-5)
chk("地球公转向心加速度 ω²R (m/s²)",           W_EORB**2 * 1.496e11, 0.0059)
chk("月球公转向心加速度 ω²R (m/s²)",           W_ROT**2 * A_EM, 0.0027)
chk("月公转 / 地公转 倍数",                    W_ROT / W_EORB, 13.4)
chk("地自转 / 地公转 倍数",                    W_IE / W_EORB, 366)
chk("地自转 / 月自转 倍数",                    W_IE / W_ROT, 27)
print(f"         月公转/地公转 = {math.log10(W_ROT/W_EORB):.2f} 个量级；地自转/月自转 = {math.log10(W_IE/W_ROT):.2f} 个量级")

print()
print("=" * 100)
print("二、§3.1 自转轴进动")
print("=" * 100)
w_prec = 2 * math.pi / (18.6 * T_EYE)
chk("进动角速度 2π/(18.6yr) (rad/s)", w_prec, 1.07e-8)
print(f"         比 Ωrot 低 {math.log10(W_ROT/w_prec):.2f} 个数量级  (论文：约 2.4)")

print()
print("=" * 100)
print("三、§3.3 潮汐加速度")
print("=" * 100)
chk("月面潮汐最大量级 2GM_eR_m/R³ (m/s²)", 2 * GM_E * R_M / A_EM**3, 2.4e-5)
chk("(R/R_E)³ 误代惩罚倍数",               (A_EM / R_E)**3, 2.2e5)
print(f"         误代惩罚 = {math.log10((A_EM/R_E)**3):.2f} 个数量级  (论文：约五个)")
tide_p = 1 / (1 - E_ORB)**3
tide_a = 1 / (1 + E_ORB)**3
chk("近地点潮汐增量 (%)", (tide_p - 1) * 100, 18, tol=0.05, unit='%')
chk("远地点潮汐减量 (%)", (1 - tide_a) * 100, 15, tol=0.05, unit='%')
print(f"         合成波动幅度 = {(tide_p - tide_a)*100:.1f}%  (论文：约 ±16%)")

print()
print("=" * 100)
print("四、表 3.1 相对论量级")
print("=" * 100)
chk("狭义 (v/c)², v=0.5 km/s",              (500 / C_L)**2, 2.8e-12)
chk("狭义 (v/c)², v=1.02 km/s",             (1020 / C_L)**2, 1.2e-11)
chk("狭义 1h 位置偏差 ½(v/c)²g₀t² (m)",     0.5 * (500/C_L)**2 * G0 * 3600**2, 3e-5)
eps_dS = 1.5 * GM_E / (C_L**2 * A_EM) * W_ROT   # 论文 ω_orb = 月球公转角速度 = Ωrot（§2.1 定义）
chk("de Sitter ε (rad/s)",                  eps_dS, 4.6e-17)
chk("de Sitter (rad/yr)",                   eps_dS * T_EYE, 1.45e-9)
chk("de Sitter 1h 位置 (g₀/6)εt³ (m)",      (G0/6) * eps_dS * 3600**3, 6e-7)
chk("de Sitter / 8°/h 零偏",                eps_dS / (8*math.pi/180/3600), 1.2e-12)
J = 0.3929 * M_M * R_M**2
chk("月球自旋角动量 J (kg·m²/s)",           J, 8.7e34, tol=0.03)
eps_LT = 2 * G * J / (C_L**2 * R_M**3)
chk("Lense-Thirring ε (rad/s)",             eps_LT, 2.5e-11)
chk("LT 1h 位置 (g₀/6)εt³ (m)",             (G0/6) * eps_LT * 3600**3, 0.31)
chk("LT / de Sitter 倍数",                  ((G0/6)*eps_LT*3600**3) / ((G0/6)*eps_dS*3600**3), 5e5, tol=0.15)
chk("LT / 8°/h 零偏",                       eps_LT / (8*math.pi/180/3600), 6e-7, tol=0.1)
dphi = GM_E/(R_E*C_L**2) - GM_M/(R_M*C_L**2)
chk("引力红移 ΔΦ/c²",                       dphi, 6.6e-10)
chk("钟差漂移 (µs/day)",                    dphi * 86400 * 1e6, 57.4, unit='µs')
chk("伪距漂移 c·Δt (km/day)",               C_L * dphi * 86400 / 1e3, 17.2, unit='km')
chk("Sagnac 延迟 Ωr²/c², r=1900km (s)",     W_ROT * (1.9e6)**2 / C_L**2, 1.1e-10)
chk("Sagnac 测距误差 (cm)",                 C_L * W_ROT * (1.9e6)**2 / C_L**2 * 100, 3, tol=0.15, unit='cm')

print()
print("=" * 100)
print("五、表 3.1 注的位置口径比值（论文用 600 s 消费级 2.8 km 作地板）")
print("=" * 100)
floor600 = 2836.2
chk("狭义 / 地板",   0.5*(500/C_L)**2*G0*3600**2 / floor600, 1e-8, tol=0.3)
chk("de Sitter / 地板", (G0/6)*eps_dS*3600**3 / floor600,  2e-10, tol=0.3)
chk("LT / 地板",       (G0/6)*eps_LT*3600**3 / floor600,   1e-4, tol=0.3)
note("注中 2.8 km 为 600 s 值，而三项相对论值为 1 h 值 —— 时间口径不一致（正文 §3.5(3) 已补注，表注尚未）")

print()
print("=" * 100)
print("六、表 5.1 纯惯导精度上限（主导项取 max）")
print("=" * 100)
def ceil_err(t, ba_mg, eps_dph):
    ba = ba_mg * 9.80665e-3
    eps = eps_dph * math.pi / 180 / 3600
    return max(0.5 * ba * t**2, (G0/6) * eps * t**3)

cons = [(60, 17.6, 1.8), (300, 441.0, 44.1), (600, 2836.2, 176.4),
        (1800, 76576.3, 1587.6), (3600, 612610.6, 6350.4)]
for t, wc, wt in cons:
    chk(f"消费级MEMS t={t}s (m)",  ceil_err(t, 1.0, 10), wc, tol=0.01)
    chk(f"战术级    t={t}s (m)",  ceil_err(t, 0.1, 0.1), wt, tol=0.01)
print("         交叉验证：消费级 t=600 由陀螺项主导（2836.4 > 1764.0），t=300 由加计项主导（441.0 > 354.5）")
chk("加计项 t=600 (m)", 0.5*9.80665e-3*600**2, 1764.0, tol=0.01)
chk("陀螺项 t=600 (m)", (G0/6)*(10*math.pi/180/3600)*600**3, 2836.2, tol=0.01)

print()
print("=" * 100)
print("七、§5.3 重对齐准则与表 5.8")
print("=" * 100)
def tra(E, eps_dph, ba_ug):
    eps = eps_dph * math.pi / 180 / 3600
    ba = ba_ug * 9.80665e-6
    return min((6*E/(G0*eps))**(1/3), (2*E/ba)**0.5)

for E, nav, adis, mem in [(10, 7.5, 1.6, 0.5), (100, 23.8, 3.5, 1.1), (500, 53.2, 6.0, 1.8)]:
    chk(f"导航级   E={E}m (min)", tra(E, 0.01, 10)/60, nav, tol=0.02)
    chk(f"ADIS16470 E={E}m (min)", tra(E, 8, 13)/60, adis, tol=0.02)
    chk(f"消费级   E={E}m (min)", tra(E, 300, 1000)/60, mem, tol=0.02)
chk("§5.3 解析 30 min 包络 (m)", (G0/6)*(8*math.pi/180/3600)*1800**3, 6.1e4, tol=0.02)
chk("§5.3 E=100m 解析重对齐 (min)", tra(100, 8, 13)/60, 3.5, tol=0.02)
note("导航级 E=100m 由加计项主导（23.8 min < 32.8 min），论文 §5.3 已说明转折点")

print()
print("=" * 100)
print("八、§3.6 / §4.x 解析律与放大倍数")
print("=" * 100)
chk("自转三次律 600s (m)",  (G0/6)*W_ROT*600**3, 155.7, tol=0.01)
chk("潮汐二次律 600s (m)",  0.5*2.4e-5*600**2, 4.32, tol=0.01)
chk("静止放大倍数",          155.8/4.4, 35, tol=0.02)
chk("平动放大倍数",          8.7e5/62.5, 1.4e4, tol=0.02)
chk("圆周放大倍数",          172.6/4.4, 39, tol=0.02)

print()
print("=" * 100)
print("九、§4.3 数值离散化相对误差 —— 论文写 (ω_sT)²/12 ≈ 7.8×10⁻¹²")
print("=" * 100)
for ws, T in [(W_ROT, 0.01), (2*math.pi*100, 0.01), (W_ROT, 1.0)]:
    print(f"     (ω_s T)²/12, ω_s={ws:.4g}, T={T}: {(ws*T)**2/12:.4g}")
note("无法由任何合理 ω_s 复现 7.8×10⁻¹²")
print()
print("  实测口径（本轮 Python 复刻，见 §4.3 与 §5.8(8)）：")
print(f"     平动模式 600 s 行程                 = {0.5*10*600**2:.4g} m")
print(f"     半步取样伪影（完全公式残差）        = 58.9072 m")
print(f"     => 实测数值离散化相对误差           = {58.9072/(0.5*10*600**2):.4g}")
print(f"     潮汐项相对贡献                     = {(62.5555-58.9072)/62.5555*100:.2f}%")
ratio = (62.5555-58.9072)/62.5555 / (58.9072/(0.5*10*600**2))
print(f"     => 潮汐贡献 / 离散化误差            = {ratio:.4g}  （论文称“约十个数量级”）")

print()
print("=" * 100)
print(f"汇总：FAIL {len(fails)} 项，NOTE {len(warns)} 项")
if fails:
    print("  失败项：")
    for f in fails:
        print("   -", f)
print("=" * 100)
