# HC Release Calculator: replika, audit, dan perluasan model fisika

[![Open In Colab](https://colab.research.google.com/assets/colab-badge.svg)](https://colab.research.google.com/github/romyirvan/hc-release-calculator/blob/main/notebooks/HC_Release_Calculator.ipynb)

**Tugas pengganti UAS: *Data Analytics in Process Safety*** (Teknik Kimia, Universitas Indonesia)
**Penyusun:** Romy Irvan Prasetyo, NPM 2506668500

Proyek ini menyelesaikan perhitungan pada workbook `HC_Leak_Calculator_v7.xlsx` (kalkulator laju dan jumlah
pelepasan hidrokarbon beserta klasifikasi tier peristiwa keselamatan proses) dengan Python, lalu
**memvalidasi**, **mengaudit**, dan **memperluasnya** dengan model fisika dan analisis probabilistik.
Seluruh pekerjaan ada dalam satu notebook yang dapat dijalankan dari atas ke bawah di Google Colab.

## Cara menjalankan (Google Colab)

1. Klik tombol **Open in Colab** di atas.
2. Pilih **Runtime → Run all**. Tidak ada file yang perlu diunggah dan tidak ada path lokal: modul Python dan
   data validasi sudah tertanam di dalam notebook. Waktu eksekusi sekitar 15 detik.
3. Untuk mencoba kasus lain, ubah formulir interaktif pada **Bagian 13** atau panggil `run_calculator(...)`.

Menjalankan secara lokal:

```bash
pip install -r requirements.txt
jupyter lab notebooks/HC_Release_Calculator.ipynb      # atau:  pytest -q
```

## Hasil utama

| Hal | Hasil |
|---|---|
| Kasus pada file (Gas, Topside, 145 menit, 5 mm, 500 psig, sel suhu kosong) | **0,1051 kg/s, 914,5 kg, 378 kg/jam, Tier 2** |
| Replika vs Excel (160 skenario, 24 skenario estimator minyak, tabel *Concrete Effect*) | galat relatif maksimum ≈ 3 × 10⁻¹³, seluruh tier identik (160/160) |
| Sel suhu kosong dibaca 0 °F oleh Excel | laju gas ≈ +10 % dibanding 100 °F; tier tetap Tier 2 |
| Diameter kritis Tier 1 (500 psig) | 6,04 mm (100 °F), 5,75 mm (0 °F) |
| Peluang tier untuk kasus ini dengan ketidakpastian input (Monte Carlo) | Tier 1 / 2 / 3 = 1 % / 99 % / 0 % |
| Peluang Tier 1 vs diameter lubang | 5 mm: 1 %, 6 mm: 46 %, 7 mm: 93 % |
| Pipa berlapis beton (retak 2,5 mm) | laju turun 77 % (CCF = 4,12), tetap Tier 2 |
| Jumlah dari Excel vs model *blowdown* (inventori 10 m³) | Excel 3,6× lebih besar; tier turun ke Tier 3 untuk inventori ≤ 5 m³ |
| Frekuensi pelepasan, pipa 6" (tabel frekuensi di file) | 1,1 × 10⁻⁴ per tahun, 27 % di antaranya Tier 1 |
| Konsekuensi lubang 5 mm | panjang nyala 5,1 m; radius 12,5 kW/m² ≈ 2,3 m; jarak LFL 8–31 m |

## Apa yang dikerjakan notebook

| Bagian | Isi |
|---|---|
| 1-3 | Memahami workbook, setup, dan implementasi Python (replika rumus sel demi sel, model terkoreksi) |
| 4 | Penyelesaian **kasus terlampir** langkah demi langkah |
| 5 | **Validasi** terhadap workbook asli: 160 skenario (semua material, lokasi, tekanan, lubang, beton) |
| 6 | **Audit** rumus: basis tekanan psig vs absolut, faktor Z tetap, suhu kosong, konstanta *hard-code*, Multiphase, jebakan *water cut* pada Condensate |
| 7 | Efek **beton** (dua orifis seri) dan faktor koreksi CCF |
| 8 | Pelepasan dari inventori terbatas (**blowdown**, isoterm dan adiabatik) |
| 9 | Peta tier, **diameter kritis**, dan sensitivitas (tornado) |
| 10 | Tabel **frekuensi kebocoran** dan simulasi **Monte Carlo** berbobot frekuensi, peluang tier kasus terlampir |
| 11 | Konsekuensi: semburan api (API 521), radiasi (Pietersen & Huerta), awan gas ke LFL (plume Gauss, Briggs) |
| 12 | **Estimator volume minyak** (Bonn Agreement) |
| 13 | Formulir interaktif (ipywidgets) |
| 14-15 | Kesimpulan, keterbatasan, saran, referensi |

## Temuan audit (ringkas)

1. Tekanan "psig" dipakai sebagai tekanan **absolut** pada rumus gas dan cairan. Pada tekanan rendah laju
   diremehkan (gas ≈ +23 % pada 50 psig bila dikoreksi; cairan ≈ +19 %). Pada 500 psig hampir tidak ada bedanya.
2. Faktor kompresibilitas tetap $Z = 0{,}9$, dan sel suhu yang kosong diam-diam dihitung 0 °F.
3. Konstanta di rumus (101.352 Pa, 16,04 g/mol) berbeda dengan sheet *DataCalc* (101.020 Pa, 16 g/mol).
4. Multiphase menghitung luas lubang dua kali; untuk Condensate dengan *water cut* bawaan 0,99, jumlah
   dikali 0,01 (mis. 84 kg Tier 2 vs 8.419 kg Tier 1), dan satuan "bopd" kurang faktor 86.400.
5. Laju dianggap konstan sepanjang durasi (tanpa penurunan tekanan): konservatif untuk pasokan terus mengalir,
   tetapi tidak mungkin secara fisik untuk inventori kecil.
6. Tabel frekuensi di *DataCalc* tidak lengkap (katup manual kosong, satuan katup aktuator tidak jelas).

Rincian, angka, dan grafik ada di notebook (Bagian 6).

## Struktur repositori

```
hc-release-calculator/
├── notebooks/HC_Release_Calculator.ipynb   # notebook utama (mandiri, sudah dieksekusi, 58 sel)
├── src/hc_release.py                        # modul Python (replika Excel, model terkoreksi, blowdown, MC, konsekuensi, minyak)
├── data/
│   ├── excel_oracle_scenarios.csv           # 160 skenario: hasil workbook asli (dihitung ulang) sebagai acuan validasi
│   ├── excel_oil_appearance.csv             # 24 skenario estimator volume minyak
│   └── excel_concrete_effect.csv            # tabel sheet "Concrete Effect"
├── figures/                                 # 14 gambar hasil notebook
├── tests/test_against_excel.py              # pytest: 166 uji kecocokan dengan Excel
├── requirements.txt
└── LICENSE                                  # MIT
```

Notebook tidak membaca folder `src/` atau `data/`: isinya sudah ditanam di sel notebook agar *Run all* di Colab
berjalan tanpa unggah file. Folder tersebut disediakan untuk penggunaan sebagai modul dan untuk `pytest`.

## Catatan metodologi

- **"Excel" sebagai acuan:** hasil acuan diperoleh dengan menulis skenario ke workbook asli lalu
  menghitung ulang dengan LibreOffice (bukan aplikasi Microsoft Excel). Kasus dasar cocok persis dengan nilai
  yang tersimpan di file.
- **Hasil bersifat estimasi awal (screening)** untuk klasifikasi tier pelaporan, bukan perhitungan desain.
- Tabel frekuensi kebocoran dipakai apa adanya dari file (satuan tidak dinyatakan; dibaca per item-tahun)
  sebagai ilustrasi analisis risiko.

## Lisensi

MIT. Lihat berkas [`LICENSE`](LICENSE).
