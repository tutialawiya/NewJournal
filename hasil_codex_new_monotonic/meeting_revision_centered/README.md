# Revisi new monotonic setelah meeting — centered tetap dipakai

- **[PDF English terbaru](Meeting_New_Monotonic_Centered_Revision_EN.pdf)** — 26 halaman.
- **[PDF Indonesia](Meeting_New_Monotonic_Centered_Revision_ID.pdf)** — 26 halaman, dengan label gambar ilmiah bersama dalam English.
- **[Excel seluruh hasil tambahan](Meeting_Centered_Revision_Results.xlsx)**.
- [Semua gambar](plots), [kode analisis](analyze_revision.py), [pembuat PDF](build_report.py), [validasi](validate_revision.py).

Pada GitHub, buka file lalu klik **Download raw file**.

## Perubahan sesuai meeting

| Arahan | Implementasi / halaman PDF |
|---|---|
| Jangan mencampur banyak versi | Hanya 5 menit original **197** dan 1 menit baru centered **310**; halaman 1 |
| Centered tetap dipakai | Lima mean pada t−5,t,t+5,t+10,t+15; dukungan sumber t−7..t+17; halaman 2 |
| Garis mean ungu sepanjang ±1 jam | Mean lengkap setiap timestamp 1 menit; lima nilai tes diberi wajik; halaman 3 |
| Tick utama 5 menit, minor 1 menit | Plot fokus; label tiap 15 menit supaya terbaca. Overview memakai tick lebih jarang |
| Konteks baseline dan recovery lebih panjang | Overview ±120 menit; halaman 4 |
| Spaghetti untuk banyak event | 189 pasangan sama, tiga seri, absolute dan anomali baseline; halaman 5. Populasi penuh 197/310 disajikan terpisah; halaman 6 |
| Fit arccot, mulai satu event | Persamaan empat parameter dan contoh utama; halaman 7–8 |
| Lanjut beberapa contoh, jangan langsung semua | Empat profil tambahan (termasuk temperature-only/no-nearby-onset); 15 fit utama untuk lima profil; halaman 9–10 |
| Kuantifikasi amplitudo, offset, durasi | B, tc, s, alpha=1/s, durasi 90–10%, RMSE dan flag; CSV/Excel serta halaman 10 |
| Periksa pemilihan jendela | Sensitivitas awal −120/−90/−60 dengan akhir tetap: 45 fit; halaman 11 |
| Pahami centered vs label data sebelumnya | Cek rata-rata blok kiri/centered/trailing terhadap suhu 5 menit tersimpan; halaman 12 |
| Case 4: keluarkan data setiap langkah | Flag kriteria, burst kontigu, gap, interval grup, alternatif penggabungan dan kode; halaman 13–15 |
| Pahami wind speed vs gust | Verifikasi langsung terhadap raw 1 detik, bukan hanya label; halaman 16 |
| Pertahankan arah pencocokan yang benar | Pembagi 197, 189 cocok pada ±20 menit; halaman 17 |
| Parameter yang sama harus satu panel | Tabel 8 kasus halaman 18; delapan perbandingan parameter per panel, ±60 menit, halaman 19–26 |

## Temuan case 4 yang benar-benar dihitung

Pada BAMNET02, 12 Maret 2025, kandidat 1 menit **05:52 UTC sudah lolos suhu DAN Eq. (2)**. Dugaan bahwa kandidat awal pasti temperature-only tidak sesuai flag aktual kasus ini. Tes angin pada kandidat 05:52 memakai jendela **05:32–06:32**, sehingga sinyal angin sesaat lemah pada 05:52 tidak berarti kriteria anginnya gagal.

Burst suhu kontigu: **05:52–05:55**, **06:14–06:16**, **06:28–06:34**. Jarak antar-anchor lolos terakhir ke pertama berikutnya **19 dan 12 menit**, sehingga `event_groups()` menggabungkannya menjadi 05:52–06:34. Aturan ini berbeda dari membandingkan awal event dengan awal event. Grup angin yang overlap ialah 03:08–07:23. Katalog memakai awal grup suhu, 05:52, sedangkan onset 5 menit adalah 06:15: selisih **23 menit**.

- Joint suhu/angin lebih dahulu + aturan gap-chain yang sama tetap menghasilkan **05:52**.
- Eksperimen lokal: bentuk run joint kontigu dahulu, lalu lockout dari onset yang disimpan (onset berikut diterima jika ≥20 menit). Hasilnya **05:52 dan 06:14**; yang kedua dekat onset original. Namun ini berpotensi memecah satu cold pool fisik menjadi dua. **Tidak diadopsi untuk katalog tahunan.**
- Toleransi matching ±30 menit memasangkan case 4, tetapi perubahan toleransi bukan perbaikan algoritma deteksi.

Lihat `case4_candidate_steps.csv`, `case4_contiguous_thermal_bursts.csv`, `case4_group_intervals.csv`, dan `case4_experimental_consolidation.csv` serta sheet Excel sepadan. Kriteria dihitung ulang dari **bulan penuh** dan onsets tiap kategori diperiksa sama dengan katalog tersimpan, baru tampilannya dipotong.

## Definisi fit dan batas interpretasinya

`T(t) = A + B * [0.5 − atan((t−tc)/s)/pi]`, dengan B>0 dan s>0. A adalah asimtot bawah; A+B asimtot atas; B amplitudo asimtotik, **bukan ΔT20** detektor. tc adalah titik tengah relatif onset original, bukan onset fisik baru. s bersatuan menit, alpha=1/s bersatuan menit⁻¹. Durasi transisi 90–10% = `2*s*tan(0.4*pi)` ≈6.155*s.

Profil pilot: contoh BAMNET01 6 Januari, lalu case 4, 2, 6, dan 7. Tiga seri per profil: raw 1 menit (`raw1`), centered mean 5 menit dari raw 1 menit (`centered`), dan suhu original 5 menit (`original5`). Ini lima profil × tiga seri =15 fit, bukan fit seluruh katalog.

Jendela utama **−90 menit sampai nilai centered lengkap terendah dalam +10..+90 menit** (waktu pertama jika ada nilai sama); ketiga seri memakai interval waktu yang sama. Ini pilihan eksploratif yang dapat diulang, bukan cutoff fisik universal. Pemulihan sesudah endpoint tidak ikut fit. Awal −120/−90/−60 diuji, menghasilkan 45 fit. `search_limit_reached` menandai endpoint di +90. Semua parameter dicari lewat bounded nonlinear least squares tanpa bobot dengan tiga tebakan awal; bounds dan algoritmanya ada di kode. Tidak ada parameter tren tambahan.

`transition_bracketed` hanya berarti waktu model 90% dan 10% berada dalam jendela, rank Jacobian=4, dan tidak menyentuh batas. Ini **bukan bukti kedua asimtot teramati atau fit benar**. Case 6 tidak bracketed untuk ketiga seri. Nilai mean centered berkorelasi, sehingga tidak diklaim interval kepercayaan formal. Fit bukan validasi cold pool; perbedaan RMSE antar-resolusi tidak membuktikan resolusi yang lebih akurat.

Normalisasi fit `(T−A)/B` berbeda dari normalisasi spaghetti `T−mean_baseline`. Baseline spaghetti adalah −90..−60, memerlukan ≥80% nilai valid. Satuan anomali spaghetti tetap °C. Jendela baseline operasional belum dijamin mewakili udara tanpa gangguan. Tidak ada interpolasi nilai hilang.

## Alignment dan agregasi yang diverifikasi

Pada lima pilot, suhu 5 menit tersimpan cocok dengan mean blok 1 menit **t..t+4** dengan MAE sekitar 0.003°C; mean centered t−2..t+2 memiliki perbedaan lebih besar. Ini mendukung interpretasi timestamp berlabel kiri pada sampel tersebut, bukan jaminan metadata universal. Selisih titik tengah fit sekitar dua menit konsisten dengan averaging-label effect. Data 5 menit **tidak digeser**; mean baru tetap centered.

Pada case 4, speed tersimpan cocok dengan mean skalar wind raw sampai MAE sekitar 0.0025/0.0024 m/s untuk 1/5 menit. Gust adalah **maksimum sampel raw dalam bin**; ini bukan definisi gust 3 detik yang diukur secara independen. Valid raw count/bin 59–60 dan 295–300. Gap maksimum gust−mean sekitar 3.09/3.21 m/s. Kecepatan mean, maksimum, dan mean vektor adalah statistik berbeda; satuannya sama. Hujan ditampilkan sebagai laju mm/h dari mm/s. Arah angin melingkar: sambungan 0°/360° diputus.

## Reproduksi dan berkas

Gunakan checkout repository beserta NetCDF BAMNET01–05 dan requirements di folder induk. Poppler diperlukan untuk pemeriksaan PDF.

```bash
python hasil_codex_new_monotonic/meeting_revision_centered/analyze_revision.py
python hasil_codex_new_monotonic/meeting_revision_centered/build_report.py
python hasil_codex_new_monotonic/meeting_revision_centered/validate_revision.py
```

`matched_temperature_profiles.npz` berisi 189×241 raw/centered dan 189×49 suhu 5 menit; indeks pasangan ada di `matched_189_profile_index.csv`. Coverage, mean, SD, semua fit dan sensitivitas, serta pemeriksaan averaging disimpan sebagai CSV. Excel menggabungkan hasil utama. `summary.json` berisi angka ringkas; `validation.json` berisi hasil pemeriksaan.

Hash katalog 197 dan 310 serta kode kedua detektor diperiksa tidak berubah. Pembahasan operasional perangkat dan secondary-temperature pada akhir transkrip tidak dijadikan koreksi data 2025 karena tidak ada prosedur kalibrasi/data diagnostik baru yang diberikan. Tidak ada perubahan propagation atau tindakan perangkat lapangan.
