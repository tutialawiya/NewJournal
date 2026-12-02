# Persamaan dan kode asli tiga model propagasi

- **[PDF Indonesia lengkap, terbaru](../Propagation_Meeting_With_Equations_Code_ID.pdf)** — 22 halaman.
- **[Full English PDF, latest revision](../Propagation_Meeting_With_Equations_Code_EN.pdf)** — 22 pages.

Input tetap **197 cold pool dari deteksi asli 5 menit**, termasuk 9 episode fallback Eq. (3). Gambar dan hasil studi sebelumnya tetap disertakan. Tidak memakai katalog 1 menit atau monotonicity baru.

| Halaman PDF lengkap | Tambahan |
|---|---|
| 3 | Simbol, satuan, konversi m/s ke km/menit, model maju vs inversi |
| 4 | Lingkaran tanpa angin: front dan waktu kedatangan |
| 5 | Lingkaran dengan angin: pusat bergerak dan persamaan kuadrat |
| 6 | Elips dengan angin: pertumbuhan semi-sumbu dan rotasi |
| 7 | Persamaan kuadrat umum untuk waktu tiba ketiga model |
| 8 | Kode asli `front_points()` dan loop penggambaran |
| 9 | Kode asli `arrival_times()` lengkap |
| 10 | Persamaan inversi, RMSE, dan kode residual |
| 11 | Kode pemilihan skenario, optimizer, dan parameter simulasi |
| 12 | Contoh hitungan 25 menit dan gambar; true vs inverted origin |

Kode diambil langsung dari `propagation.py` dan `run_study.py` dengan nomor baris asli; baris panjang dibungkus secara visual. Ketiga model memakai fungsi yang sama dengan pengaturan berbeda. Angin adalah adveksi yang ditentukan; rasio/orientasi elips data nyata merupakan skenario. Kecepatan propagasi `c` berbeda dari wind speed/gust lokal. Estimasi asal BAMNET tetap bersyarat, bukan sumber terverifikasi.

`Equations_and_Actual_Code_ID.pdf` dan `_EN.pdf` hanya berisi sepuluh halaman tambahan. `Three_Models_25min.png` adalah gambar contoh hitungan dari fungsi model asli. `validation.json` mencatat pemeriksaan rumus, teks PDF, dan hash kode/input/hasil yang tetap sama. Tujuh unit test model lulus.

Untuk membuat ulang PDF, gunakan dependensi proyek dan Poppler (`pdfseparate`, `pdfunite`):

```bash
python model_propagation/build_equations_code_report.py
```

Pembuatan laporan hanya membaca hasil tersimpan. PDF lama dan ZIP studi lama tetap merupakan arsip versi sebelumnya.
