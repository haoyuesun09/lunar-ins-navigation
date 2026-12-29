# -*- coding: utf-8 -*-
"""Regenerate the paper figures with English labels into figures_en/.

Strategy: copy the data files the original scripts need into a scratch directory,
rewrite each source script (translate Chinese strings, redirect WS/OUT to the
scratch dir, switch fonts to Times New Roman), exec it, then rename the outputs
to the file names the English manuscript expects.
"""
import io, os, re, shutil, sys, traceback

SCRIPTS = r"<LOCAL_PATH> Thoughts\05-IMU_navigation\复算脚本"
ZCODE = r"<LOCAL_PATH>"
HERE = os.path.dirname(os.path.abspath(__file__))
OUT_EN = os.path.join(HERE, "figures_en").replace("\\", "/")
SCRATCH = os.path.join(HERE, "_figscratch").replace("\\", "/")

os.makedirs(OUT_EN, exist_ok=True)
if os.path.isdir(SCRATCH):
    shutil.rmtree(SCRATCH)
os.makedirs(SCRATCH)

# ---- copy needed data files into the scratch dir ----
for fn in os.listdir(ZCODE):
    if fn.endswith(".npz") or (fn.endswith(".json") and os.path.getsize(
            os.path.join(ZCODE, fn)) < 20_000_000):
        shutil.copy2(os.path.join(ZCODE, fn), os.path.join(SCRATCH, fn))
print("scratch data files:", len(os.listdir(SCRATCH)))

MAP = {
    # ---- fig 2.1 ----
    "月球公转轨道（白道面）": "Lunar orbital plane",
    "地月连线": "Earth--Moon line",
    "地球": "Earth",
    "月球": "Moon",
    "轨道面法线": "orbital-plane normal",
    "自转轴": "spin axis",
    "自转方向": "rotation direction",
    "公转方向": "orbital direction",
    "潮汐锁定：自转周期 = 公转周期，月球始终以同一面朝向地球":
        "Tidal locking: rotation period = orbital period, the same face always toward Earth",
    "示意图（未按比例）": "Schematic (not to scale)",
    # ---- fig 4.x ----
    "IMU解算（无公转）": "IMU solution (tide excluded)",
    "IMU解算（无自转+公转）": "IMU solution (rotation + tide excluded)",
    "ln(误差/m)": "ln(error / m)",
    "不同解算方法的误差对比": "Error comparison across strategies",
    "轨迹对比 — 月球 — ": "Trajectory comparison --- Moon --- ",
    "匀加速直线": "uniformly accelerated translation",
    "匀角圆周": "uniform circular",
    "静止": "stationary",
    "未考虑公转+自转": "rotation + tide excluded",
    "未考虑公转": "tide excluded",
    "真实轨迹": "true trajectory",
    # ---- fig 4.7 ----
    "加速度计输出（机体）": "Accelerometer output (body frame)",
    "陀螺输出（机体）": "Gyro output (body frame)",
    # ---- fig 5.2 / 5.3 ----
    "Fig.5.2  月面漫游车真实轨迹、纯惯导与融合轨迹对比":
        "Fig. 5.2  Lunar rover: true, INS-only and fused trajectories",
    "Fig.5.3  纯惯导与融合方案的位置误差随时间演化（对数坐标）":
        "Fig. 5.3  Position error versus time, INS-only and fused (log scale)",
    "INS + 视觉里程计": "INS + visual odometry",
    "VO 观测噪声 ~ 0.4 m": "VO observation noise ~ 0.4 m",
    "东向位置 (m)": "East position (m)",
    "北向位置 (m)": "North position (m)",
    "位置误差 (m, log 尺度)": "Position error (m, log scale)",
    "真实轨迹（割草机式折线）": "True trajectory (lawnmower pattern)",
    "纯惯导（无融合）": "INS only (no fusion)",
    # ---- fig 5.1 / 5.8 / 5.9 ----
    "不同等级 IMU 的纯惯导定位精度上限（月球 $g_0$=1.625 m/s²，对数坐标）":
        "Pure-inertial accuracy ceiling by IMU grade (lunar $g_0$=1.625 m/s$^2$, log scale)",
    "位置误差 (m)": "Position error (m)",
    "位置误差上限 (m)": "Error ceiling (m)",
    "消费级 MEMS (1 mg, 10°/h)": "Consumer MEMS (1 mg, 10 deg/h)",
    "战术/航天级 (0.1 mg, 0.1°/h)": "Tactical / space grade (0.1 mg, 0.1 deg/h)",
    "(a) 5° 初始航向误差（匀速直线）":
        "(a) 5 deg initial heading error (constant velocity straight line)",
    "(b) 终点误差随初始对准误差的变化":
        "(b) End-point error versus initial alignment error",
    "INS+位置修正融合": "INS + position aiding",
    "纯惯导（开环）": "INS only (open loop)",
    "纯惯导仿真终点": "INS-only simulation end point",
    "融合误差 (~0.15 m)": "Fused error (~0.15 m)",
    "行驶时间 t (s)": "Travel time $t$ (s)",
    "行驶终点误差 (m)": "End-point error (m)",
    "初始航向误差 (deg)": "Initial heading error (deg)",
    "$v\\,t\\,\\sin\\Delta\\psi$（解析）": "$v\\,t\\,\\sin\\Delta\\psi$ (analytic)",
    "加速度计零偏 (µg)": "Accelerometer bias ($\\mu$g)",
    "陀螺零偏稳定性 (deg/hr)": "Gyro bias stability (deg/h)",
    "所需重对齐周期 (min)": "Required realignment cadence (min)",
    "控制纯惯导误差 < 100 m 所需重对齐周期\\n（月球 g=1.625 m/s²；陀螺主导与加计主导取最小）":
        "Realignment cadence needed to hold pure-inertial error < 100 m\\n"
        "(lunar g = 1.625 m/s$^2$; minimum of the gyro- and accel-dominated terms)",
    "导航级\\n(0.01°/h, 10 µg)": "Navigation grade\\n(0.01 deg/h, 10 $\\mu$g)",
    "战术级\\n(ADIS16470)\\n(8°/h, 13 µg)": "Tactical (ADIS16470)\\n(8 deg/h, 13 $\\mu$g)",
    "消费级 MEMS\\n(300°/h, 1 mg)": "Consumer MEMS\\n(300 deg/h, 1 mg)",
    "导航级 (0.01°/h, 10 µg)": "Navigation grade (0.01 deg/h, 10 $\\mu$g)",
    "战术级 (ADIS16470)\\n(8°/h, 13 µg)": "Tactical (ADIS16470)\\n(8 deg/h, 13 $\\mu$g)",
    "消费级 MEMS (300°/h, 1 mg)": "Consumer MEMS (300 deg/h, 1 mg)",
    # ---- monte-carlo figures ----
    "导航时间 t (s)": "Navigation time $t$ (s)",
    "INS+VO 融合 95% 置信带 (20 seeds)": "INS+VO fusion, 95% CI (20 seeds)",
    "位置误差 (m, log)": "Position error (m, log)",
    "纯惯导中位数": "INS-only median",
    "融合中位数": "Fused median",
    "VO 观测噪声 0.4 m": "VO observation noise 0.4 m",
    "Fig.5.3 纯惯导与融合误差演化·20种子95%置信带 (1 mg / 1°/h, §5.2)":
        "Fig. 5.3  INS-only and fused error evolution, 95% CI over 20 seeds "
        "(1 mg / 1 deg/h, Sec. 5.2)",
    "Fig.5.4 ADIS16470 纯惯导与融合·20种子95%置信带 (§5.3)":
        "Fig. 5.4  ADIS16470 INS-only and fused, 95% CI over 20 seeds (Sec. 5.3)",
    "Fig.5.5 NCLT 真实 rover 轨迹·注入 MS-25 器件误差·8 种子 95% 置信带":
        "Fig. 5.5  NCLT real rover trajectory, MS-25 device error injected, "
        "95% CI over 8 seeds",
    "三维位置误差 (m, log)": "3-D position error (m, log)",
    "定位观测噪声 ~0.3 m": "Positioning observation noise ~0.3 m",
    "融合 95% 置信带 (8 seeds)": "Fusion 95% CI (8 seeds)",
    # ---- nclt pipeline ----
    "真值-合成": "truth-synthesised",
    "真实 IMU 测量": "true IMU measurement",
}

# Sort by length so that longer keys win.
KEYS = sorted(MAP, key=len, reverse=True)

FONT_BLOCK = (
    'plt.rcParams["font.family"] = "serif"\n'
    'plt.rcParams["font.serif"] = ["Times New Roman", "DejaVu Serif"]\n'
    'plt.rcParams["mathtext.fontset"] = "stix"\n'
    'plt.rcParams["axes.unicode_minus"] = False\n'
)


def translate(src: str) -> str:
    for k in KEYS:
        src = src.replace(k, MAP[k])
    # redirect workspace paths to the scratch dir
    src = re.sub(r'(WS|OUT)\s*=\s*r?"<LOCAL_PATH>\\\.zcode\\workspace\\default"',
                 lambda m: f'{m.group(1)} = r"{SCRATCH}"', src)
    src = re.sub(r'(WS|OUT)\s*=\s*r\'<LOCAL_PATH>\\\.zcode\\workspace\\default\'',
                 lambda m: f'{m.group(1)} = r"{SCRATCH}"', src)
    src = re.sub(r'out\s*=\s*r?"<LOCAL_PATH>\\\.zcode\\workspace\\default\\',
                 lambda m: f'out = r"{SCRATCH}/', src)
    # replace the CJK font setup block
    src = re.sub(r'plt\.rcParams\["font\.sans-serif"\][^\n]*\n', "", src)
    src = src.replace('plt.rcParams["axes.unicode_minus"] = False\n', "")
    src = src.replace("import matplotlib.pyplot as plt\n",
                      "import matplotlib.pyplot as plt\n" + FONT_BLOCK)
    return src


# script file -> {produced file name: destination name in figures_en/}
JOBS = {
    "regen_fig21.py": {"fig2-1_new.png": "fig2-1_diyue.png"},
    "regen_fig4x.py": {
        "fig4-1_new.png": "fig4-1_stationary_traj.png",
        "fig4-2_new.png": "fig4-2_stationary_err.png",
        "fig4-3_new.png": "fig4-3_translation_traj.png",
        "fig4-4_new.png": "fig4-4_translation_err.png",
        "fig4-5_new.png": "fig4-5_rotation_traj.png",
        "fig4-6_new.png": "fig4-6_rotation_err.png",
    },
    "regen_fig47.py": {"fig4-7_new.png": "fig4-7_rotation_imu.png"},
    "regen_fig52_53.py": {
        "fig5-2_new.png": "fig5-2_fusion_traj.png",
        "fig5-3_new.png": "fig5-3_fusion_err.png",
    },
    "regen_fig59_v3.py": {"fig5-9_new.png": "fig5-9_realign2d.png"},
    "regen_ana_figs.py": {
        "fig5-1_new.png": "fig5-1_accceil.png",
        "fig5-8_new.png": "fig5-8_alignment.png",
    },
    "mc_figures.py": {"fig5-4_mc.png": "fig5-4_realvalidate.png"},
    "mc_nclt_agg.py": {"fig5-6_mc.png": "fig5-5_nclt.png"},
}

for script, renames in JOBS.items():
    path = os.path.join(SCRIPTS, script)
    code = translate(io.open(path, encoding="utf-8").read())
    code = code.replace('if __name__ == "__main__":\n', "")
    try:
        g = {"__name__": "__main__", "__file__": path}
        exec(compile(code, script, "exec"), g)
    except Exception:
        print("!! FAILED", script)
        traceback.print_exc()
        continue
    for src_name, dst_name in renames.items():
        s = os.path.join(SCRATCH, src_name)
        if os.path.exists(s):
            shutil.copy2(s, os.path.join(OUT_EN, dst_name))
            print("  ->", dst_name)
        else:
            print("  ?? missing", src_name, "from", script)

print("\nfigures_en now has", len(os.listdir(OUT_EN)), "files")
