# Forecast iradiasi PLTS IPP Kupang (ECMWF)

Prakiraan iradiasi harian untuk PLTS IPP Kupang (Oelpuah, Kabupaten Kupang, NTT – 5 MWp) yang dibaca oleh web
**Monitoring IPP Kupang** untuk menghitung forecast produksi per zona.

## Cara kerja

1. GitHub Actions berjalan otomatis 2× sehari (±18:23 WITA untuk run 00z dan ±06:23 WITA untuk run 12z),
   bisa juga dijalankan manual dari tab **Actions → Forecast ECMWF IPP Kupang → Run workflow**.
2. `forecast_kupang.py` mengambil run IFS terbaru dari **ECMWF Open Data** (resolusi 0.1°, cadangan 0.25°),
   hanya field `ssrd` (radiasi matahari permukaan) dan `tcc` (tutupan awan) lewat file `.index` + HTTP Range.
3. Nilai di titik grid terdekat lokasi PLTS (−10.15°, 123.75°) dikonversi ke bidang modul (POA, miring 10° menghadap
   utara, albedo 0.2) memakai model Erbs + HDKR (`ghi_to_poa_kupang.py`), lalu dijumlahkan per hari WITA.
4. Hasil ditulis ke `data/kupang.json` (terbaru) dan arsip ringkas per run di `data/arsip/`.

## Isi `data/kupang.json`

| Kolom | Keterangan |
|---|---|
| `run` | Waktu mulai run ECMWF (UTC) |
| `harian[]` | `tgl` (WITA), `ghi` & `poa` (kWh/m² per hari), `awan` (% tutupan awan siang), `lengkap` (hari tercakup penuh) |
| `seri[]` | Rata-rata W/m² per interval 3/6 jam (`mulai` dalam WITA), plus `tcc` (%) |

Forecast produksi (kWh per zona) dihitung di web Monitoring: POA × faktor koreksi dari sensor IMT POA × kWp × PR aktual.

## Site tambahan (Monitoring Portofolio PLTS)

Run yang sama juga dipakai untuk site lain di `sites.json` (koordinat, zona waktu, dan bidang modul; boleh lebih dari satu
bidang, mis. atap timur-barat). Hasilnya `data/<id>.json` dengan format yang sama seperti `kupang.json`, dibaca web
**Monitoring Portofolio PLTS**. Hasil Kupang tidak berubah; bila satu site gagal diproses, Kupang dan site lain tetap jalan.

## Sumber & lisensi data

Sumber data: **ECMWF** (European Centre for Medium-Range Weather Forecasts) – ECMWF Open Data, lisensi
[CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Data telah diolah (dipilih satu titik, dikonversi ke POA dan
dijumlahkan harian); hasilnya bukan produk resmi ECMWF dan ECMWF tidak bertanggung jawab atas penggunaannya.
