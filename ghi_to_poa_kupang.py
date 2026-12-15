"""
ghi_to_poa_kupang.py
=====================

Tool konversi GHI (Global Horizontal Irradiance, hasil ukur pyranometer
mendatar) menjadi estimasi POA (Plane-of-Array Irradiance, radiasi yang
sebenarnya diterima bidang panel surya yang miring), khusus untuk site
IPP Kupang.

Kenapa dibutuhkan
------------------
Pyranometer di site biasanya dipasang mendatar dan mengukur GHI, sementara
panel PV terpasang pada kemiringan (tilt) tertentu. PR yang dihitung dengan
GHI mentah (bukan POA) bisa bias musiman, karena rasio GHI:POA berubah
mengikuti pergeseran posisi matahari (deklinasi) sepanjang tahun. Standar
IEC 61724-1 mensyaratkan PR dihitung memakai radiasi in-plane (POA), bukan
GHI, untuk perbandingan performa yang konsisten.

Parameter site (dari PVsyst project report yang diberikan user, Project
summary IPP Kupang):
    Latitude   : -10.15 derajat (LS)
    Longitude  : 123.75 derajat (BT)
    Altitude   : 58 m
    Timezone   : UTC+8 (WITA)
    Tilt       : 10 derajat
    Azimuth    : -0.3 derajat dalam konvensi PVsyst untuk belahan bumi
                  selatan (0 derajat = Utara, negatif = ke arah Timur).
                  Artinya panel menghadap HAMPIR TEPAT UTARA (optimal untuk
                  lintang selatan), miring 0.3 derajat ke timur dari utara
                  murni - praktis bisa dianggap azimuth = 0 (Utara).
    Albedo     : 0.20 (reflektansi tanah/permukaan sekitar array)

Metodologi
----------
1. Posisi matahari (solar zenith & azimuth) dihitung per jam dengan rumus
   deklinasi matahari (Cooper 1969) dan equation of time (Spencer 1971) -
   akurasinya biasanya dalam +-0.3 derajat, cukup untuk keperluan PR.
2. GHI instan (W/m^2) didekomposisi menjadi komponen DNI (direct normal)
   dan DHI (diffuse horizontal) memakai model Erbs et al. (1982), yang
   mengestimasi fraksi diffuse dari clearness index kt = GHI/GHI_ekstraterestrial.
3. DNI + DHI + GHI ditransposisikan ke bidang panel miring (POA) memakai
   model anisotropic HDKR / Hay-Davies-Klucher-Reindl, yang memperhitungkan
   komponen beam langsung, diffuse isotropic+circumsolar+horizon
   brightening, dan pantulan tanah (ground-reflected, pakai albedo).

CATATAN PENTING - yang TIDAK dimasukkan dalam konversi ini:
- Near-shading (baris panel saling menaungi di sudut matahari rendah) -
  ini faktor rugi terpisah di level array, bukan bagian dari radiasi
  insiden pada bidang panel itu sendiri. PVsyst report user menyebut
  "Linear shadings: Fast (table)" tapi tabelnya tidak tersedia di sini.
- Soiling (debu/kotoran pada permukaan modul).
Jadi POA hasil tool ini adalah "POA tanpa shading/soiling" - estimasi
radiasi teoritis yang jatuh ke bidang panel berdasarkan geometri matahari
saja, bukan radiasi efektif setelah semua rugi array.

Cara pakai
----------
    from ghi_to_poa_kupang import ghi_to_poa, SITE_KUPANG

    poa, info = ghi_to_poa(
        ghi_w_m2=850.0,
        date_str="2026-10-15",
        hour=12,          # jam lokal WITA, bilangan bulat 0-23 (titik ukur per jam)
        site=SITE_KUPANG,
    )
    print(poa, info["correction_factor"])  # W/m^2, dan rasio POA/GHI

Atau proses satu hari penuh / banyak jam sekaligus dengan `convert_series()`.
"""

import json
import math
from datetime import date


# ---------------------------------------------------------------------------
# Parameter site IPP Kupang (dari PVsyst project report)
# ---------------------------------------------------------------------------
SITE_KUPANG = {
    "latitude_deg": -10.15,     # negatif = Lintang Selatan
    "longitude_deg": 123.75,    # Bujur Timur
    "altitude_m": 58.0,
    "tz_offset_hours": 8.0,     # WITA = UTC+8
    "tilt_deg": 10.0,
    "surface_azimuth_deg": 0.0,  # menghadap Utara (azimuth PVsyst -0.3 ~ 0, diabaikan karena sangat kecil)
    "albedo": 0.20,
}

SOLAR_CONSTANT = 1367.0  # W/m^2, konstanta matahari rata-rata di puncak atmosfer


def _deg2rad(d):
    return d * math.pi / 180.0


def _rad2deg(r):
    return r * 180.0 / math.pi


def day_of_year(date_str):
    y, m, d = (int(x) for x in date_str.split("-"))
    return date(y, m, d).timetuple().tm_yday


def solar_declination_deg(n):
    """Deklinasi matahari (derajat), rumus Cooper (1969)."""
    return 23.45 * math.sin(_deg2rad(360.0 / 365.0 * (284 + n)))


def equation_of_time_minutes(n):
    """Equation of time (menit), rumus Spencer (1971) via pendekatan umum."""
    b = _deg2rad(360.0 / 365.0 * (n - 81))
    return 9.87 * math.sin(2 * b) - 7.53 * math.cos(b) - 1.5 * math.sin(b)


def solar_position(lat_deg, lon_deg, tz_offset_hours, date_str, hour_decimal):
    """
    Hitung posisi matahari (zenith & azimuth, derajat) untuk satu titik waktu.

    hour_decimal : jam lokal (sesuai tz_offset_hours), boleh pecahan,
                   misal 13.5 = jam 13:30.
    Azimuth dikembalikan dalam konvensi kompas: 0 derajat = Utara,
    90 derajat = Timur, 180 = Selatan, 270 = Barat (searah jarum jam).
    """
    n = day_of_year(date_str)
    decl = solar_declination_deg(n)
    eot = equation_of_time_minutes(n)

    lstm = 15.0 * tz_offset_hours  # Local Standard Time Meridian
    time_correction_min = 4.0 * (lon_deg - lstm) + eot
    local_solar_time = hour_decimal + time_correction_min / 60.0

    hour_angle_deg = 15.0 * (local_solar_time - 12.0)

    lat_r = _deg2rad(lat_deg)
    decl_r = _deg2rad(decl)
    ha_r = _deg2rad(hour_angle_deg)

    cos_zenith = math.sin(lat_r) * math.sin(decl_r) + math.cos(lat_r) * math.cos(decl_r) * math.cos(ha_r)
    cos_zenith = max(-1.0, min(1.0, cos_zenith))
    zenith_deg = _rad2deg(math.acos(cos_zenith))
    elevation_deg = 90.0 - zenith_deg

    sin_zenith = math.sin(_deg2rad(zenith_deg))
    if sin_zenith < 1e-6:
        azimuth_deg = 180.0  # matahari tepat di zenith, azimuth tak terdefinisi -> default
    else:
        sin_az = -math.sin(ha_r) * math.cos(decl_r) / sin_zenith
        cos_az = (math.sin(decl_r) * math.cos(lat_r) - math.cos(decl_r) * math.sin(lat_r) * math.cos(ha_r)) / sin_zenith
        sin_az = max(-1.0, min(1.0, sin_az))
        cos_az = max(-1.0, min(1.0, cos_az))
        azimuth_deg = _rad2deg(math.atan2(sin_az, cos_az))
        if azimuth_deg < 0:
            azimuth_deg += 360.0

    return {
        "day_of_year": n,
        "declination_deg": decl,
        "equation_of_time_min": eot,
        "hour_angle_deg": hour_angle_deg,
        "zenith_deg": zenith_deg,
        "elevation_deg": elevation_deg,
        "azimuth_deg": azimuth_deg,
    }


def extraterrestrial_normal_irradiance(n):
    """I_on (W/m^2): radiasi ekstraterestrial pada bidang normal, akibat
    eksentrisitas orbit bumi (rumus Spencer 1971, cukup akurat)."""
    b = _deg2rad(360.0 * (n - 1) / 365.0)
    return SOLAR_CONSTANT * (
        1.000110
        + 0.034221 * math.cos(b) + 0.001280 * math.sin(b)
        + 0.000719 * math.cos(2 * b) + 0.000077 * math.sin(2 * b)
    )


def erbs_decomposition(ghi, zenith_deg, n):
    """
    Model dekomposisi Erbs et al. (1982): memisahkan GHI menjadi DNI & DHI
    berdasarkan clearness index kt = GHI / GHI_ekstraterestrial_horizontal.

    Return: (dni, dhi) dalam W/m^2.
    """
    if ghi is None or ghi <= 0 or zenith_deg >= 90.0:
        return 0.0, 0.0

    i_on = extraterrestrial_normal_irradiance(n)
    cos_z = math.cos(_deg2rad(zenith_deg))
    ghi_et = i_on * cos_z  # GHI ekstraterestrial (di luar atmosfer, horizontal)
    if ghi_et <= 0:
        return 0.0, ghi

    kt = ghi / ghi_et
    kt = max(0.0, min(kt, 1.2))  # klip ke rentang wajar

    if kt <= 0.22:
        kd_ratio = 1.0 - 0.09 * kt
    elif kt <= 0.80:
        kd_ratio = (
            0.9511 - 0.1604 * kt + 4.388 * kt**2
            - 16.638 * kt**3 + 12.336 * kt**4
        )
    else:
        kd_ratio = 0.165

    kd_ratio = max(0.0, min(kd_ratio, 1.0))
    dhi = kd_ratio * ghi
    dni = (ghi - dhi) / cos_z if cos_z > 0.01 else 0.0
    dni = max(0.0, dni)
    return dni, dhi


def angle_of_incidence_deg(zenith_deg, sun_azimuth_deg, tilt_deg, surface_azimuth_deg):
    """Sudut datang matahari terhadap bidang panel miring (derajat),
    pakai rumus kompas (convention-agnostic, 0=Utara searah jarum jam)."""
    zr = _deg2rad(zenith_deg)
    tr = _deg2rad(tilt_deg)
    daz = _deg2rad(sun_azimuth_deg - surface_azimuth_deg)
    cos_aoi = math.cos(zr) * math.cos(tr) + math.sin(zr) * math.sin(tr) * math.cos(daz)
    cos_aoi = max(-1.0, min(1.0, cos_aoi))
    return _rad2deg(math.acos(cos_aoi)), cos_aoi


def hdkr_transposition(dni, dhi, ghi, zenith_deg, sun_azimuth_deg, n, site):
    """
    Model transposisi anisotropic HDKR (Hay-Davies-Klucher-Reindl).
    Mengembalikan POA global (W/m^2) beserta rincian komponennya.
    """
    tilt = site["tilt_deg"]
    surf_az = site["surface_azimuth_deg"]
    albedo = site["albedo"]

    aoi_deg, cos_aoi = angle_of_incidence_deg(zenith_deg, sun_azimuth_deg, tilt, surf_az)
    cos_z = math.cos(_deg2rad(zenith_deg))

    # komponen beam (langsung)
    if zenith_deg < 90.0 and cos_aoi > 0:
        poa_beam = dni * cos_aoi
    else:
        poa_beam = 0.0

    # komponen pantulan tanah (ground-reflected)
    poa_ground = ghi * albedo * (1 - math.cos(_deg2rad(tilt))) / 2.0

    # komponen diffuse anisotropic (HDKR)
    i_on = extraterrestrial_normal_irradiance(n)
    ai = dni / i_on if i_on > 0 else 0.0           # anisotropy index
    ai = max(0.0, min(ai, 1.0))

    if cos_z > 0.01:
        rb = cos_aoi / cos_z
    else:
        rb = 0.0
    rb = max(0.0, rb)

    f_mod = math.sqrt(max(dni, 0.0) / max(ghi, 1e-6)) if ghi > 0 else 0.0
    f_mod = max(0.0, min(f_mod, 1.0))

    iso_term = (1 - ai) * (1 + math.cos(_deg2rad(tilt))) / 2.0 * (1 + f_mod * math.sin(_deg2rad(tilt / 2.0)) ** 3)
    circ_term = ai * rb

    poa_diffuse = dhi * (circ_term + iso_term)

    poa_global = poa_beam + poa_diffuse + poa_ground
    poa_global = max(0.0, poa_global)

    return {
        "poa_global": poa_global,
        "poa_beam": poa_beam,
        "poa_diffuse": poa_diffuse,
        "poa_ground": poa_ground,
        "aoi_deg": aoi_deg,
        "anisotropy_index": ai,
    }


def ghi_to_poa(ghi_w_m2, date_str, hour, site=None):
    """
    Fungsi utama: konversi satu nilai GHI instan (W/m^2) pada tanggal & jam
    tertentu menjadi estimasi POA (W/m^2).

    Parameters
    ----------
    ghi_w_m2 : float atau None/"N/A" -> radiasi horizontal terukur pyranometer (W/m^2)
    date_str : "YYYY-MM-DD"
    hour     : jam lokal WITA (0-23), titik ukur (boleh pecahan)
    site     : dict parameter site (default SITE_KUPANG)

    Returns
    -------
    (poa_w_m2, info_dict) - poa_w_m2 adalah float atau None kalau GHI tidak
    tersedia; info_dict berisi rincian perhitungan termasuk correction_factor
    (= POA/GHI).
    """
    if site is None:
        site = SITE_KUPANG

    if ghi_w_m2 is None or ghi_w_m2 == "N/A":
        return None, {"reason": "GHI tidak tersedia"}

    pos = solar_position(site["latitude_deg"], site["longitude_deg"], site["tz_offset_hours"], date_str, hour)
    n = pos["day_of_year"]

    if pos["zenith_deg"] >= 90.0 or ghi_w_m2 <= 0:
        return 0.0, {**pos, "dni": 0.0, "dhi": 0.0, "correction_factor": None, "note": "matahari di bawah horizon / GHI nol"}

    dni, dhi = erbs_decomposition(ghi_w_m2, pos["zenith_deg"], n)
    trans = hdkr_transposition(dni, dhi, ghi_w_m2, pos["zenith_deg"], pos["azimuth_deg"], n, site)

    correction_factor = trans["poa_global"] / ghi_w_m2 if ghi_w_m2 > 0 else None

    info = {
        **pos,
        "dni_w_m2": dni,
        "dhi_w_m2": dhi,
        **trans,
        "correction_factor": correction_factor,
    }
    return trans["poa_global"], info


def convert_series(hourly_ghi, date_str, site=None):
    """
    Konversi satu hari penuh sekaligus.

    hourly_ghi : dict {hour(int): ghi_w_m2 atau None/"N/A"}
    Return     : dict {hour: {"ghi":.., "poa":.., "correction_factor":..}}
    """
    out = {}
    for h, ghi in hourly_ghi.items():
        poa, info = ghi_to_poa(ghi, date_str, h, site=site)
        out[h] = {
            "ghi_w_m2": None if ghi in (None, "N/A") else ghi,
            "poa_w_m2": poa,
            "correction_factor": info.get("correction_factor"),
            "aoi_deg": info.get("aoi_deg"),
            "zenith_deg": info.get("zenith_deg"),
        }
    return out


if __name__ == "__main__":
    # Contoh pemakaian singkat kalau file ini dijalankan langsung
    example_day = {h: v for h, v in {
        6: 60, 7: 250, 8: 490, 9: 700, 10: 870, 11: 950, 12: 980,
        13: 960, 14: 880, 15: 740, 16: 500, 17: 250, 18: 40,
    }.items()}
    result = convert_series(example_day, "2026-10-15")
    print(f"{'Jam':>4} {'GHI (W/m2)':>12} {'POA (W/m2)':>12} {'Faktor':>8} {'AOI (deg)':>10}")
    for h in sorted(result):
        r = result[h]
        cf = f"{r['correction_factor']:.3f}" if r["correction_factor"] is not None else "-"
        aoi = f"{r['aoi_deg']:.1f}" if r["aoi_deg"] is not None else "-"
        print(f"{h:>4} {r['ghi_w_m2']:>12} {r['poa_w_m2']:>12.1f} {cf:>8} {aoi:>10}")
