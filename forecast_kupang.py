#!/usr/bin/env python3
"""
Prakiraan iradiasi PLTS IPP Kupang (Oelpuah, 5 MWp) dari ECMWF Open Data (model IFS).

Alur:
1. Cari run IFS terbaru (00z / 12z) yang filenya sudah lengkap di data.ecmwf.int (resolusi 0.1°, cadangan 0.25°).
2. Unduh hanya field ssrd (radiasi matahari permukaan, akumulasi J/m²) dan tcc (tutupan awan) per langkah 3/6 jam,
   memakai file .index + HTTP Range (tidak mengunduh file GRIB utuh).
3. Ambil nilai di titik grid terdekat lokasi PLTS, hitung energi GHI per interval, sebar per 5 menit mengikuti
   posisi matahari, konversi ke bidang modul (POA, miring 10° menghadap utara) dengan model Erbs + HDKR
   (modul ghi_to_poa_kupang.py), lalu jumlahkan per hari WITA.
4. Tulis data/kupang.json (dibaca web Monitoring IPP Kupang) dan arsip ringkas per run di data/arsip/.

Sumber data: ECMWF Open Data, lisensi CC BY 4.0 (https://creativecommons.org/licenses/by/4.0/).
Data diolah (dipilih titik Kupang, dikonversi ke POA dan dijumlahkan harian); bukan produk resmi ECMWF.
"""
import datetime as dt
import json
import math
import os
import re
import sys
import tempfile
import time
import urllib.error
import urllib.request

import eccodes

from ghi_to_poa_kupang import (SITE_KUPANG, erbs_decomposition, extraterrestrial_normal_irradiance,
                               hdkr_transposition, solar_position)

ROOT = os.environ.get('ECMWF_ROOT', 'https://data.ecmwf.int/forecasts')
OUT_DIR = os.environ.get('OUT_DIR', os.path.join(os.path.dirname(os.path.abspath(__file__)), 'data'))
LAT, LON = SITE_KUPANG['latitude_deg'], SITE_KUPANG['longitude_deg']
TZ_JAM = SITE_KUPANG['tz_offset_hours']
PARAMS = ('ssrd', 'tcc')
LANGKAH_MAKS = int(os.environ.get('LANGKAH_MAKS', '198'))   # jam; cukup untuk H+0..H+7 dari run 00z maupun 12z
RESOL = tuple(os.environ.get('RESOL', '0p1,0p25').split(','))  # 0.1° diutamakan, 0.25° cadangan
MENIT_SUB = 5                                                  # resolusi integrasi posisi matahari (menit)
UA = 'forecast-ipp-kupang/1.0 (PLTS IPP Kupang monitoring; github actions)'
SITES_FILE = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'sites.json')  # site tambahan (Monitoring Portofolio)


def log(*a):
    print(*a, flush=True)


def ambil(url, rentang=None, coba=4):
    """GET dengan retry; rentang = (awal, panjang) untuk HTTP Range."""
    for i in range(coba):
        req = urllib.request.Request(url, headers={'User-Agent': UA})
        if rentang:
            req.add_header('Range', 'bytes=%d-%d' % (rentang[0], rentang[0] + rentang[1] - 1))
        try:
            with urllib.request.urlopen(req, timeout=120) as r:
                data = r.read()
            if rentang and len(data) != rentang[1]:
                raise IOError('panjang data %d != %d' % (len(data), rentang[1]))
            return data
        except urllib.error.HTTPError as e:
            if e.code == 404:
                return None
            err = e
        except Exception as e:  # noqa: BLE001 - jaringan
            err = e
        time.sleep(3 * (i + 1))
    raise RuntimeError('Gagal mengambil %s: %s' % (url, err))


def langkah_perlu(jam_run):
    """Langkah 3 jam s/d 144, lalu 6 jam (sesuai jadwal IFS oper 00z/12z)."""
    s = list(range(0, 145, 3)) + list(range(150, 361, 6))
    return [x for x in s if x <= LANGKAH_MAKS]


def daftar_langkah(run, resol):
    """Baca listing direktori run -> {langkah: nama_dasar_file}."""
    url = '%s/%s/%02dz/ifs/%s/oper/' % (ROOT, run.strftime('%Y%m%d'), run.hour, resol)
    html = ambil(url)
    if not html:
        return {}, url
    out = {}
    for m in re.finditer(r'(\d{14})-(\d+)h-oper-fc(-sfc)?\.index', html.decode('utf-8', 'replace')):
        out[int(m.group(2))] = m.group(0)[:-len('.index')]
    return out, url


def pilih_run(sekarang):
    """Run 00z/12z terbaru yang lengkap (cek 4 run terakhir)."""
    t = sekarang.replace(minute=0, second=0, microsecond=0)
    t = t.replace(hour=12 if t.hour >= 12 else 0)
    for k in range(4):
        run = t - dt.timedelta(hours=12 * k)
        for resol in RESOL:
            ada, url = daftar_langkah(run, resol)
            perlu = langkah_perlu(run.hour)
            kurang = [s for s in perlu if s not in ada]
            log('Run %s %s: %d file langkah, kurang %d' % (run.strftime('%Y-%m-%d %Hz'), resol, len(ada), len(kurang)))
            if ada and not kurang:
                return run, resol, ada, url
    raise RuntimeError('Tidak ada run ECMWF 00z/12z yang lengkap dalam 2 hari terakhir.')


def unduh_field(run, base_url, ada, langkah, tujuan):
    """Unduh field ssrd & tcc semua langkah ke satu file GRIB (byte range dari .index)."""
    n = 0
    with open(tujuan, 'wb') as f:
        for s in langkah:
            nama = ada[s]
            idx = ambil(base_url + nama + '.index')
            if idx is None:
                raise RuntimeError('Index hilang: ' + nama)
            jam_lokal = (run.hour + s + TZ_JAM) % 24                # jam WITA saat langkah ini berlaku
            for baris in idx.decode('utf-8', 'replace').splitlines():
                if not baris.strip():
                    continue
                r = json.loads(baris)
                if r.get('param') == 'tcc' and not 6 <= jam_lokal <= 18:
                    continue                                          # tutupan awan hanya perlu siang hari
                if r.get('param') in PARAMS and r.get('levtype', 'sfc') == 'sfc':
                    f.write(ambil(base_url + nama + '.grib2', (int(r['_offset']), int(r['_length']))))
                    n += 1
    return n


def baca_titik(path):
    """Nilai titik grid terdekat -> {(param, langkah): nilai}, info titik."""
    nilai, info = {}, None
    with open(path, 'rb') as f:
        while True:
            gid = eccodes.codes_grib_new_from_file(f)
            if gid is None:
                break
            try:
                p = eccodes.codes_get(gid, 'shortName')
                s = int(eccodes.codes_get(gid, 'endStep'))
                near = eccodes.codes_grib_find_nearest(gid, LAT, LON)[0]
                nilai[(p, s)] = float(near['value'])
                if info is None:
                    info = {'lat': round(float(near['lat']), 3), 'lon': round(float(near['lon']), 3),
                            'jarak_km': round(float(near['distance']), 2)}
            finally:
                eccodes.codes_release(gid)
    return nilai, info


def lokal(t_utc):
    t = t_utc + dt.timedelta(hours=TZ_JAM)
    return t.strftime('%Y-%m-%d'), t.hour + t.minute / 60.0 + t.second / 3600.0


def g0h(t_utc):
    """Radiasi ekstraterestrial horizontal (W/m²) & posisi matahari pada waktu UTC."""
    tgl, jam = lokal(t_utc)
    pos = solar_position(LAT, LON, TZ_JAM, tgl, jam)
    cz = math.cos(math.radians(pos['zenith_deg']))
    return max(0.0, extraterrestrial_normal_irradiance(pos['day_of_year']) * cz), pos


def interval_ke_poa(t0, t1, e_wh):
    """Sebar energi GHI satu interval (Wh/m²) per MENIT_SUB menit mengikuti posisi matahari, konversi ke POA.
    Return: daftar (waktu_utc_tengah, ghi_wh, poa_wh) per sub-langkah."""
    dtm = dt.timedelta(minutes=MENIT_SUB)
    subs, t = [], t0
    while t < t1:
        tengah = t + dtm / 2
        g, pos = g0h(tengah)
        subs.append((tengah, g, pos))
        t += dtm
    e0 = sum(g for _, g, _ in subs) * MENIT_SUB / 60.0           # energi ekstraterestrial interval (Wh/m²)
    if e0 <= 1e-6 or e_wh <= 0:
        return [(tm, 0.0, 0.0) for tm, _, _ in subs]
    kt = min(max(e_wh / e0, 0.0), 0.85)                           # clearness index interval
    hasil = []
    for tm, g, pos in subs:
        ghi = kt * g                                              # W/m²
        if ghi <= 0 or pos['zenith_deg'] >= 89.5:
            hasil.append((tm, ghi * MENIT_SUB / 60.0, 0.0))
            continue
        n = pos['day_of_year']
        dni, dhi = erbs_decomposition(ghi, pos['zenith_deg'], n)
        poa = hdkr_transposition(dni, dhi, ghi, pos['zenith_deg'], pos['azimuth_deg'], n, SITE_KUPANG)['poa_global']
        hasil.append((tm, ghi * MENIT_SUB / 60.0, poa * MENIT_SUB / 60.0))
    # skala agar total GHI interval sama persis dengan ECMWF (kt dipotong 0.85 tidak mengubah total)
    tot = sum(x[1] for x in hasil)
    f = e_wh / tot if tot > 0 else 0.0
    return [(tm, gh * f, pw * f) for tm, gh, pw in hasil]


def olah(run, nilai):
    """Hitung seri 3/6-jam & harian WITA dari nilai titik."""
    ssrd = {s: v for (p, s), v in nilai.items() if p == 'ssrd'}
    tcc = {s: v for (p, s), v in nilai.items() if p == 'tcc'}
    ssrd.setdefault(0, 0.0)
    langkah = sorted(ssrd)
    seri, sub = [], []
    for a, b in zip(langkah, langkah[1:]):
        e_wh = max(0.0, (ssrd[b] - ssrd[a]) / 3600.0)            # J/m² -> Wh/m²
        t0, t1 = run + dt.timedelta(hours=a), run + dt.timedelta(hours=b)
        ss = interval_ke_poa(t0, t1, e_wh)
        sub.extend(ss)
        jam = (b - a)
        seri.append({
            'mulai': (t0 + dt.timedelta(hours=TZ_JAM)).strftime('%Y-%m-%dT%H:%M'),
            'jam': jam,
            'ghi': round(e_wh / jam, 1),                          # rata-rata W/m² interval
            'poa': round(sum(x[2] for x in ss) / jam, 1),
            'tcc': None if b not in tcc else round(max(0.0, min(1.0, tcc[b])) * 100),
        })
    hari = {}
    for tm, gh, pw in sub:
        tgl, _ = lokal(tm)
        h = hari.setdefault(tgl, {'ghi': 0.0, 'poa': 0.0})
        h['ghi'] += gh
        h['poa'] += pw
    # tutupan awan siang (07-17 WITA) per hari dari nilai instan tcc
    awan = {}
    for s, v in tcc.items():
        t = run + dt.timedelta(hours=s)
        tgl, jam = lokal(t)
        if 7 <= jam <= 17:
            awan.setdefault(tgl, []).append(max(0.0, min(1.0, v)))
    akhir = run + dt.timedelta(hours=langkah[-1])
    harian = []
    for tgl in sorted(hari):
        d0 = dt.datetime.strptime(tgl, '%Y-%m-%d').replace(tzinfo=dt.timezone.utc) - dt.timedelta(hours=TZ_JAM)
        lengkap = run <= d0 + dt.timedelta(hours=4) and akhir >= d0 + dt.timedelta(hours=20)   # 04:00-20:00 WITA tercakup
        harian.append({
            'tgl': tgl,
            'ghi': round(hari[tgl]['ghi'] / 1000.0, 3),            # kWh/m²
            'poa': round(hari[tgl]['poa'] / 1000.0, 3),
            'awan': round(sum(awan[tgl]) / len(awan[tgl]) * 100) if awan.get(tgl) else None,
            'lengkap': bool(lengkap),
        })
    return seri, harian


def tulis(run, resol, info, seri, harian, n_field):
    os.makedirs(os.path.join(OUT_DIR, 'arsip', run.strftime('%Y')), exist_ok=True)
    dibuat = dt.datetime.now(dt.timezone.utc).strftime('%Y-%m-%dT%H:%MZ')
    doc = {
        'versi': 1,
        'sumber': 'ECMWF Open Data – model IFS (oper), resolusi %s°' % resol.replace('p', '.'),
        'lisensi': 'CC BY 4.0 – https://creativecommons.org/licenses/by/4.0/',
        'atribusi': 'Sumber data: ECMWF (European Centre for Medium-Range Weather Forecasts). Diolah: dipilih titik '
                    'IPP Kupang, dikonversi ke bidang modul (POA) dan dijumlahkan per hari WITA.',
        'run': run.strftime('%Y-%m-%dT%H:%MZ'),
        'resol': resol,
        'dibuat': dibuat,
        'lokasi': {'lat': LAT, 'lon': LON, 'tilt': SITE_KUPANG['tilt_deg'], 'hadap': 'utara',
                   'albedo': SITE_KUPANG['albedo'], 'grid': info},
        'satuan': {'harian': 'kWh/m² per hari WITA', 'seri': 'W/m² rata-rata interval, waktu mulai WITA', 'awan': '%'},
        'harian': harian,
        'seri': seri,
        'n_field': n_field,
    }
    with open(os.path.join(OUT_DIR, 'kupang.json'), 'w') as f:
        json.dump(doc, f, ensure_ascii=False, separators=(',', ':'))
    arsip = {k: doc[k] for k in ('run', 'resol', 'dibuat', 'harian')}
    with open(os.path.join(OUT_DIR, 'arsip', run.strftime('%Y'), run.strftime('%Y%m%d%H') + '.json'), 'w') as f:
        json.dump(arsip, f, ensure_ascii=False, separators=(',', ':'))
    return doc


def baca_sites():
    """Daftar site tambahan dari sites.json (boleh tidak ada). Kesalahan file tidak menghentikan forecast Kupang."""
    try:
        with open(SITES_FILE, encoding='utf-8') as f:
            return [s for s in json.load(f).get('sites', []) if s.get('id')]
    except FileNotFoundError:
        return []
    except Exception as e:  # noqa: BLE001
        log('sites.json tidak terbaca: %s' % e)
        return []


def run_sama(path, run, resol):
    try:
        with open(path) as f:
            d = json.load(f)
        return d.get('run') == run.strftime('%Y-%m-%dT%H:%MZ') and d.get('resol') == resol
    except Exception:  # noqa: BLE001
        return False


def olah_site(path, run, s):
    """Forecast satu site tambahan dari file GRIB yang sama (field global) - hasil Kupang tidak berubah.
    Bila site punya beberapa bidang modul (mis. atap timur-barat), POA = rata-rata berbobot antar bidang."""
    global LAT, LON, TZ_JAM, SITE_KUPANG
    asal = (LAT, LON, TZ_JAM, SITE_KUPANG)
    try:
        LAT, LON, TZ_JAM = float(s['latitude_deg']), float(s['longitude_deg']), float(s['tz_offset_hours'])
        nilai, info = baca_titik(path)
        bidang = s.get('bidang') or [{'tilt_deg': s.get('tilt_deg', 10), 'surface_azimuth_deg': s.get('surface_azimuth_deg', 0), 'bobot': 1}]
        hasil = []
        for b in bidang:
            SITE_KUPANG = {'latitude_deg': LAT, 'longitude_deg': LON, 'altitude_m': float(s.get('altitude_m', 0)),
                           'tz_offset_hours': TZ_JAM, 'tilt_deg': float(b['tilt_deg']),
                           'surface_azimuth_deg': float(b['surface_azimuth_deg']), 'albedo': float(s.get('albedo', 0.2))}
            hasil.append((float(b.get('bobot', 1)), olah(run, nilai)))
    finally:
        LAT, LON, TZ_JAM, SITE_KUPANG = asal
    tot = sum(w for w, _ in hasil) or 1.0
    seri, harian = hasil[0][1]
    for i, h in enumerate(harian):
        h['poa'] = round(sum(w * r[1][i]['poa'] for w, r in hasil) / tot, 3)
    for i, x in enumerate(seri):
        x['poa'] = round(sum(w * r[0][i]['poa'] for w, r in hasil) / tot, 1)
    return seri, harian, info, bidang


def tulis_site(run, resol, s, info, seri, harian, bidang, n_field):
    tz = float(s['tz_offset_hours'])
    zona = {7.0: 'WIB', 8.0: 'WITA', 9.0: 'WIT'}.get(tz, 'UTC%+g' % tz)
    doc = {
        'versi': 1,
        'site': s['id'],
        'nama': s.get('nama', s['id']),
        'sumber': 'ECMWF Open Data – model IFS (oper), resolusi %s°' % resol.replace('p', '.'),
        'lisensi': 'CC BY 4.0 – https://creativecommons.org/licenses/by/4.0/',
        'atribusi': 'Sumber data: ECMWF (European Centre for Medium-Range Weather Forecasts). Diolah: dipilih titik '
                    '%s, dikonversi ke bidang modul (POA) dan dijumlahkan per hari %s.' % (s.get('nama', s['id']), zona),
        'run': run.strftime('%Y-%m-%dT%H:%MZ'),
        'resol': resol,
        'dibuat': dt.datetime.now(dt.timezone.utc).strftime('%Y-%m-%dT%H:%MZ'),
        'lokasi': {'lat': float(s['latitude_deg']), 'lon': float(s['longitude_deg']), 'tz': tz, 'bidang': bidang,
                   'albedo': float(s.get('albedo', 0.2)), 'grid': info},
        'satuan': {'harian': 'kWh/m² per hari %s' % zona, 'seri': 'W/m² rata-rata interval, waktu mulai %s' % zona, 'awan': '%'},
        'harian': harian,
        'seri': seri,
        'n_field': n_field,
    }
    with open(os.path.join(OUT_DIR, s['id'] + '.json'), 'w') as f:
        json.dump(doc, f, ensure_ascii=False, separators=(',', ':'))
    return doc


def main():
    sekarang = dt.datetime.now(dt.timezone.utc)
    if os.environ.get('SEKARANG'):
        sekarang = dt.datetime.strptime(os.environ['SEKARANG'], '%Y-%m-%dT%H:%MZ').replace(tzinfo=dt.timezone.utc)
    lama = os.path.join(OUT_DIR, 'kupang.json')
    run, resol, ada, url = pilih_run(sekarang)
    paksa = bool(os.environ.get('PAKSA'))
    sites = baca_sites()
    perlu_kupang = paksa or not run_sama(lama, run, resol)
    perlu_site = [s for s in sites if paksa or not run_sama(os.path.join(OUT_DIR, s['id'] + '.json'), run, resol)]
    if not perlu_kupang and not perlu_site:
        log('Run %s %s sudah diproses – tidak ada yang baru.' % (run.strftime('%Y-%m-%dT%H:%MZ'), resol))
        return 0
    langkah = langkah_perlu(run.hour)
    with tempfile.TemporaryDirectory() as tmp:
        path = os.path.join(tmp, 'kupang.grib2')
        n = unduh_field(run, url, ada, langkah, path)
        log('Field diunduh: %d (%.1f MB)' % (n, os.path.getsize(path) / 1e6))
        if perlu_kupang:
            nilai, info = baca_titik(path)
            if not any(p == 'ssrd' for p, _ in nilai):
                raise RuntimeError('Field ssrd tidak ditemukan')
            seri, harian = olah(run, nilai)
            doc = tulis(run, resol, info, seri, harian, n)
            log('Titik grid: %s' % json.dumps(info))
            for h in doc['harian']:
                log('%s  GHI %.2f  POA %.2f kWh/m²  awan %s%%  %s' % (h['tgl'], h['ghi'], h['poa'], h['awan'], 'lengkap' if h['lengkap'] else 'parsial'))
        for s in perlu_site:  # site tambahan: kegagalan satu site tidak menghentikan yang lain maupun Kupang
            try:
                seri_s, harian_s, info_s, bidang = olah_site(path, run, s)
                tulis_site(run, resol, s, info_s, seri_s, harian_s, bidang, n)
                log('Site %s – titik grid %s: %s' % (s['id'], json.dumps(info_s),
                    ', '.join('%s POA %.2f' % (h['tgl'], h['poa']) for h in harian_s if h['lengkap'])))
            except Exception as e:  # noqa: BLE001
                log('Site %s gagal diproses: %s' % (s.get('id'), e))
    return 0


if __name__ == '__main__':
    sys.exit(main())
