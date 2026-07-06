#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
天文日期推导算法 · Python 实现（链式数据流版）

输入两个日期，结合儒略日、太阳黄经、月相、恒星时、轨道力学、
宇宙学常量、黑洞蒸发（霍金辐射）等天文公式，通过 SHA-256 哈希混合，
最终唯一映射到夏秋过渡带（太阳黄经 142°~172° 对应日期区间）。
年份由输入日期中较晚者决定，不依赖系统当前时间。

性质：确定性伪随机。相同输入永远得到相同输出。
用途：娱乐 / 趣味生成器，不具备真实天文预测意义。
"""

import hashlib
import math
from datetime import date, timedelta


# ============================================================
# 常量定义
# ============================================================

TROPICAL_YEAR  = 365.24219          # 回归年长度（天）
SYNODIC_MONTH  = 29.530588853       # 朔望月长度（天）
JD_J2000       = 2451545.0          # J2000.0 历元儒略日
JD_NEW_MOON    = 2451550.1          # 参考新月儒略日

G              = 6.67430e-11        # 万有引力常量 (m³·kg⁻¹·s⁻²)
M_SUN          = 1.98892e30         # 太阳质量 (kg)
GM_SUN         = 1.32712440018e20   # 太阳引力参数 GM (m³/s²)
AU             = 1.495978707e11     # 天文单位 (m)
C_LIGHT        = 2.99792458e8       # 光速 (m/s)

H0             = 67.4               # 哈勃常数 (km/s/Mpc)
AGE_UNIVERSE   = 13.787e9           # 宇宙年龄 (年)
M_GALAXY       = 1.5e12             # 银河系质量 (太阳质量)
MPC_TO_KM      = 3.0857e19          # 1 Mpc 换算 km

H_BAR          = 1.054571817e-34    # 约化普朗克常数 (J·s)
K_B            = 1.380649e-23       # 玻尔兹曼常数 (J/K)
EVAP_COEFF     = 5120.0 * math.pi * G**2 / (H_BAR * C_LIGHT**4)  # 霍金蒸发系数 (s·kg⁻³)


# ============================================================
# 链节 ① 历法时间 → 儒略日 JD
# ============================================================

def date_to_jd(d: date) -> float:
    """Fliegel-Van Flandern 算法：公历日期 → 儒略日"""
    year, month, day = d.year, d.month, d.day
    a = (14 - month) // 12
    y = year + 4800 - a
    m = month + 12 * a - 3
    jd = day + (153 * m + 2) // 5 + 365 * y + y // 4 - y // 100 + y // 400 - 32045
    return float(jd)


# ============================================================
# 链节 ② JD → 世纪数 T
# ============================================================

def jd_to_t(jd: float) -> float:
    """儒略日 → J2000 世纪数"""
    return (jd - JD_J2000) / 36525.0


# ============================================================
# 链节 ③ T → 太阳真黄经 λ☉
# ============================================================

def t_to_solar_longitude(t: float) -> float:
    """世纪数 T → 太阳真黄经（度）"""
    L0 = (280.46646 + 36000.76983 * t) % 360.0
    M_deg = (357.52911 + 35999.05029 * t) % 360.0
    M = math.radians(M_deg)
    C = (1.914602 * math.sin(M)
         + 0.019993 * math.sin(2 * M)
         + 0.000289 * math.sin(3 * M))
    return (L0 + C) % 360.0


# ============================================================
# 链节 ④ λ☉ → 季节相位 season
# ============================================================

def solar_longitude_to_season(lon: float) -> int:
    """太阳黄经 → 季节索引 (0春 1夏 2秋 3冬)"""
    return int(lon // 90)


# ============================================================
# 链节 ⑤ JD → 格林尼治恒星时 GMST
# ============================================================

def jd_to_gmst(jd: float) -> float:
    """儒略日 → 格林尼治平恒星时（度）"""
    return (280.46061837 + 360.98564736629 * (jd - JD_J2000)) % 360.0


# ============================================================
# 链节 ⑥ JD → 月相 age / phase
# ============================================================

def jd_to_moon_phase(jd: float) -> tuple[float, float]:
    """儒略日 → (月相年龄(天), 月相角度(度))"""
    age = (jd - JD_NEW_MOON) % SYNODIC_MONTH
    phase = age / SYNODIC_MONTH * 360.0
    return age, phase


# ============================================================
# 链节 ⑦ λ☉ + 月相 → 天球角距离 Δθ
# ============================================================

def compute_angular_distance(lon1: float, phase1: float,
                             lon2: float, phase2: float) -> float:
    """太阳黄经 + 月相角度 → 天球角距离（度）"""
    # 虚拟坐标：黄经→赤经，月相→赤纬
    alpha1 = math.radians(lon1)
    delta1 = math.radians(phase1 / 2.0 - 90.0)
    alpha2 = math.radians(lon2)
    delta2 = math.radians(phase2 / 2.0 - 90.0)

    cos_d = (math.sin(delta1) * math.sin(delta2)
             + math.cos(delta1) * math.cos(delta2) * math.cos(alpha1 - alpha2))
    cos_d = max(-1.0, min(1.0, cos_d))  # clamp
    return math.degrees(math.acos(cos_d))


# ============================================================
# 链节 ⑧ Δθ → 轨道动力学
# ============================================================

def compute_orbital_dynamics(delta_theta: float) -> dict:
    """天球角距离 → 轨道动力学量"""
    r_eff = AU * (1.0 + delta_theta / 360.0)

    v_orbit = math.sqrt(GM_SUN / r_eff)
    v_esc   = math.sqrt(2.0 * GM_SUN / r_eff)
    T_orbit = 2.0 * math.pi * math.sqrt(r_eff**3 / GM_SUN)

    M_galaxy_kg = M_GALAXY * M_SUN
    r_s = 2.0 * G * M_galaxy_kg / (C_LIGHT ** 2)

    return {
        "r_eff":    r_eff,
        "v_orbit":  v_orbit,
        "v_esc":    v_esc,
        "T_orbit":  T_orbit,
        "r_s":      r_s,
    }


# ============================================================
# 链节 ⑨ 轨道能标 → 宇宙学尺度放大
# ============================================================

def compute_cosmology(v_esc: float, djd: float) -> dict:
    """逃逸速度 + 时间跨度 → 宇宙学量"""
    H0_si = H0 / MPC_TO_KM
    t_hubble = 1.0 / H0_si
    t_hubble_year = t_hubble / (365.25 * 86400.0)

    energy_scale = v_esc / C_LIGHT
    cosmo_mix = AGE_UNIVERSE * (1.0 + energy_scale) * (1.0 + djd / 1e6)

    return {
        "t_hubble_year": t_hubble_year,
        "cosmo_mix":     cosmo_mix,
    }


# ============================================================
# 链节 ⑩ 宇宙学量 → 黑洞蒸发（霍金辐射）
# ============================================================

def compute_hawking_evaporation(cosmo_mix: float, r_s: float) -> dict:
    """宇宙学量 + 史瓦西半径 → 黑洞蒸发量"""
    # 有效黑洞质量（用 cosmo_mix 调制）
    M_bh = (C_LIGHT**2 * r_s) / (2.0 * G) * (1.0 + cosmo_mix / AGE_UNIVERSE)

    # 霍金温度
    T_hawking = (H_BAR * C_LIGHT**3) / (8.0 * math.pi * G * M_bh * K_B)

    # 蒸发寿命
    t_evap = EVAP_COEFF * M_bh**3
    t_evap_year = t_evap / (365.25 * 86400.0)

    return {
        "M_bh":        M_bh,
        "T_hawking":   T_hawking,
        "t_evap":      t_evap,
        "t_evap_year": t_evap_year,
    }


# ============================================================
# 链节 ⑪ 全链折叠 → SHA-256 哈希
# ============================================================

def build_hash(chain_data: dict) -> int:
    """拼接全链数据 → SHA-256 → 大整数"""
    parts = [
        f"{chain_data['JD1']:.6f}",
        f"{chain_data['JD2']:.6f}",
        f"{chain_data['dJD']:.6f}",
        f"{chain_data['T1']:.9f}",
        f"{chain_data['T2']:.9f}",
        f"{chain_data['lon1']:.6f}",
        f"{chain_data['lon2']:.6f}",
        f"{chain_data['season1']}",
        f"{chain_data['season2']}",
        f"{chain_data['GMST1']:.6f}",
        f"{chain_data['GMST2']:.6f}",
        f"{chain_data['age1']:.6f}",
        f"{chain_data['age2']:.6f}",
        f"{chain_data['delta_theta']:.6f}",
        f"{chain_data['v_orbit']:.6f}",
        f"{chain_data['v_esc']:.6f}",
        f"{chain_data['T_orbit']:.6f}",
        f"{chain_data['r_s']:.6e}",
        f"{chain_data['t_hubble_year']:.6e}",
        f"{chain_data['cosmo_mix']:.6e}",
        f"{chain_data['M_bh']:.6e}",
        f"{chain_data['T_hawking']:.6e}",
        f"{chain_data['t_evap_year']:.6e}",
    ]
    payload = "|".join(parts)
    digest = hashlib.sha256(payload.encode("utf-8")).hexdigest()
    return int(digest, 16)


# ============================================================
# 链节 ⑫ 哈希 → 映射到夏秋过渡带
# ============================================================

# 夏秋过渡带：太阳黄经 142°~172° 对应的固定日期区间
_SUMMER_AUTUMN_START_MONTH = 8
_SUMMER_AUTUMN_START_DAY   = 15
_SUMMER_AUTUMN_END_MONTH   = 9
_SUMMER_AUTUMN_END_DAY     = 15


def map_to_date(h: int, target_year: int) -> date:
    """大整数 H → 落在夏秋过渡带内的日期"""
    start = date(target_year, _SUMMER_AUTUMN_START_MONTH, _SUMMER_AUTUMN_START_DAY)
    end   = date(target_year, _SUMMER_AUTUMN_END_MONTH, _SUMMER_AUTUMN_END_DAY)
    N = (end - start).days + 1
    offset = h % N
    return start + timedelta(days=offset)


# ============================================================
# 主流程：串联全部链节
# ============================================================

def derive_date(d1: date, d2: date) -> date:
    """
    输入两个日期，推导出夏秋过渡带内的一个日期。

    参数:
        d1, d2: 两个输入日期（不应落在夏秋过渡带内，避免同季共振）

    返回:
        落在夏秋过渡带（太阳黄经 142°~172° 对应区间）内的日期，
        年份固定为 2026。
    """
    target_year = 2026

    # ① 历法 → 儒略日
    JD1 = date_to_jd(d1)
    JD2 = date_to_jd(d2)
    dJD = abs(JD1 - JD2)

    # ② JD → 世纪数 T
    T1 = jd_to_t(JD1)
    T2 = jd_to_t(JD2)

    # ③ T → 太阳真黄经
    lon1 = t_to_solar_longitude(T1)
    lon2 = t_to_solar_longitude(T2)

    # ④ λ☉ → 季节
    season1 = solar_longitude_to_season(lon1)
    season2 = solar_longitude_to_season(lon2)

    # ⑤ JD → 恒星时
    GMST1 = jd_to_gmst(JD1)
    GMST2 = jd_to_gmst(JD2)

    # ⑥ JD → 月相
    age1, phase1 = jd_to_moon_phase(JD1)
    age2, phase2 = jd_to_moon_phase(JD2)

    # ⑦ λ☉ + 月相 → 天球角距离
    delta_theta = compute_angular_distance(lon1, phase1, lon2, phase2)

    # ⑧ Δθ → 轨道动力学
    orbital = compute_orbital_dynamics(delta_theta)

    # ⑨ 轨道能标 → 宇宙学
    cosmo = compute_cosmology(orbital["v_esc"], dJD)

    # ⑩ 宇宙学量 → 黑洞蒸发
    hawking = compute_hawking_evaporation(cosmo["cosmo_mix"], orbital["r_s"])

    # ⑪ 全链折叠 → 哈希
    chain_data = {
        "JD1": JD1, "JD2": JD2, "dJD": dJD,
        "T1": T1, "T2": T2,
        "lon1": lon1, "lon2": lon2,
        "season1": season1, "season2": season2,
        "GMST1": GMST1, "GMST2": GMST2,
        "age1": age1, "age2": age2,
        "delta_theta": delta_theta,
        "v_orbit": orbital["v_orbit"],
        "v_esc":   orbital["v_esc"],
        "T_orbit": orbital["T_orbit"],
        "r_s":     orbital["r_s"],
        "t_hubble_year": cosmo["t_hubble_year"],
        "cosmo_mix":     cosmo["cosmo_mix"],
        "M_bh":        hawking["M_bh"],
        "T_hawking":   hawking["T_hawking"],
        "t_evap_year": hawking["t_evap_year"],
    }
    H = build_hash(chain_data)

    # ⑫ 映射到夏秋过渡带
    result = map_to_date(H, target_year)
    return result


# ============================================================
# 详细输出版（展示全链中间结果）
# ============================================================

def derive_date_verbose(d1: date, d2: date) -> date:
    """同 derive_date，但打印全链中间结果"""
    target_year = 2026

    print("=" * 64)
    print("  天文日期推导算法 · 链式数据流")
    print("=" * 64)
    print(f"  输入 D1 = {d1}")
    print(f"  输入 D2 = {d2}")
    print(f"  目标年份 = {target_year}")
    print("-" * 64)

    # ①
    JD1 = date_to_jd(d1)
    JD2 = date_to_jd(d2)
    dJD = abs(JD1 - JD2)
    print(f"  ① 儒略日:    JD1={JD1:.2f}  JD2={JD2:.2f}  dJD={dJD:.2f} 天")

    # ②
    T1 = jd_to_t(JD1)
    T2 = jd_to_t(JD2)
    print(f"  ② 世纪数:    T1={T1:.6f}  T2={T2:.6f}")

    # ③
    lon1 = t_to_solar_longitude(T1)
    lon2 = t_to_solar_longitude(T2)
    print(f"  ③ 太阳黄经:  λ☉1={lon1:.4f}°  λ☉2={lon2:.4f}°")

    # ④
    season_names = ["春", "夏", "秋", "冬"]
    season1 = solar_longitude_to_season(lon1)
    season2 = solar_longitude_to_season(lon2)
    print(f"  ④ 季节:      D1={season_names[season1]}  D2={season_names[season2]}")

    # ⑤
    GMST1 = jd_to_gmst(JD1)
    GMST2 = jd_to_gmst(JD2)
    print(f"  ⑤ 恒星时:    GMST1={GMST1:.4f}°  GMST2={GMST2:.4f}°")

    # ⑥
    age1, phase1 = jd_to_moon_phase(JD1)
    age2, phase2 = jd_to_moon_phase(JD2)
    moon_names = ["新月", "蛾眉月", "上弦", "盈凸月", "满月", "亏凸月", "下弦", "残月"]
    def moon_name(age_days):
        idx = int(age_days / SYNODIC_MONTH * 8) % 8
        return moon_names[idx]
    print(f"  ⑥ 月相:      age1={age1:.2f}天({moon_name(age1)})  age2={age2:.2f}天({moon_name(age2)})")

    # ⑦
    delta_theta = compute_angular_distance(lon1, phase1, lon2, phase2)
    print(f"  ⑦ 天球夹角:  Δθ={delta_theta:.4f}°")

    # ⑧
    orbital = compute_orbital_dynamics(delta_theta)
    print(f"  ⑧ 轨道力学:  r_eff={orbital['r_eff']/AU:.4f} AU")
    print(f"               v_orbit={orbital['v_orbit']/1000:.2f} km/s")
    print(f"               v_esc={orbital['v_esc']/1000:.2f} km/s")
    print(f"               T_orbit={orbital['T_orbit']/86400:.2f} 天")
    print(f"               r_s(银河)={orbital['r_s']:.2e} m")

    # ⑨
    cosmo = compute_cosmology(orbital["v_esc"], dJD)
    print(f"  ⑨ 宇宙学:    t_hubble={cosmo['t_hubble_year']:.2e} 年")
    print(f"               cosmo_mix={cosmo['cosmo_mix']:.2e} 年")

    # ⑩
    hawking = compute_hawking_evaporation(cosmo["cosmo_mix"], orbital["r_s"])
    print(f"  ⑩ 黑洞蒸发:  M_bh={hawking['M_bh']:.2e} kg")
    print(f"               T_hawking={hawking['T_hawking']:.2e} K")
    print(f"               t_evap={hawking['t_evap_year']:.2e} 年")

    # ⑪
    chain_data = {
        "JD1": JD1, "JD2": JD2, "dJD": dJD,
        "T1": T1, "T2": T2,
        "lon1": lon1, "lon2": lon2,
        "season1": season1, "season2": season2,
        "GMST1": GMST1, "GMST2": GMST2,
        "age1": age1, "age2": age2,
        "delta_theta": delta_theta,
        "v_orbit": orbital["v_orbit"],
        "v_esc":   orbital["v_esc"],
        "T_orbit": orbital["T_orbit"],
        "r_s":     orbital["r_s"],
        "t_hubble_year": cosmo["t_hubble_year"],
        "cosmo_mix":     cosmo["cosmo_mix"],
        "M_bh":        hawking["M_bh"],
        "T_hawking":   hawking["T_hawking"],
        "t_evap_year": hawking["t_evap_year"],
    }
    H = build_hash(chain_data)
    print(f"  ⑪ SHA-256:   H={hex(H)[:40]}...")

    # ⑫
    start = date(target_year, _SUMMER_AUTUMN_START_MONTH, _SUMMER_AUTUMN_START_DAY)
    end   = date(target_year, _SUMMER_AUTUMN_END_MONTH, _SUMMER_AUTUMN_END_DAY)
    N = (end - start).days + 1
    offset = H % N
    result = map_to_date(H, target_year)
    print(f"  ⑫ 映射:      夏秋过渡带 N={N}天  offset={offset}天")
    print("=" * 64)
    print(f"  ★ 结果日期:  {result}")
    print("=" * 64)

    return result


# ============================================================
# 命令行入口
# ============================================================

if __name__ == "__main__":
    import sys

    if len(sys.argv) >= 3:
        d1 = date.fromisoformat(sys.argv[1])
        d2 = date.fromisoformat(sys.argv[2])
    else:
        # 默认示例
        d1 = date(1990, 5, 20)
        d2 = date(2024, 1, 1)

    derive_date_verbose(d1, d2)
