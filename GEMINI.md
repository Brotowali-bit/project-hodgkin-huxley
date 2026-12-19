# Aturan Project: Simulasi Numerik Model Hodgkin-Huxley

## Aturan Wajib Bahasa C
- Wajib menggunakan standar C89 murni (`-std=c89 -Wall -Wextra -pedantic`).
- Header yang diizinkan hanya: `stdio.h`, `stdlib.h`, dan `math.h`.
- Tanpa pustaka numerik eksternal.
- Semua komentar wajib gaya C89 (`/* ... */`), dilarang memakai `//`.
- Semua deklarasi variabel harus diletakkan di awal blok `{ ... }`.
- Dilarang memakai `for (int i = 0; ...)` atau VLA.
- Seluruh algoritma numerik (biseksi, Newton-Raphson, Euler, RK4) wajib ditulis sendiri.
- Perintah kompilasi standar: `gcc -std=c89 -Wall -Wextra -pedantic -O2 src/hodgkin_huxley.c -o hh_sim.exe -lm`

## Aturan Komentar Kode
- Setiap fungsi wajib diberi satu komentar ringkas tepat di atasnya (gaya C89 `/* ... */`).
- Tulis langsung tujuan teknis fungsi: apa yang dihitung/dilakukan, parameter penting jika perlu, nilai kembalian/efek samping, serta satuan atau acuan persamaan (mis. `Eq 5`).
- Dilarang menulis komentar naratif, basa-basi, atau log perubahan agen (mis. "saya akan mengubah...", "bagian ini diperbaiki agar...", "fungsi ini dibuat untuk...").
- Di dalam isi fungsi, komentari hanya logika teknis yang tidak langsung terlihat dari kode (seperti penanganan singularitas `0/0` atau alasan `t_k = k * dt`). Jangan komentari baris yang sudah jelas (seperti `i++`, inisialisasi standar, atau `return`).
- Contoh komentar yang benar:
  - `/* Laju aktivasi n (Eq 5), 1/ms; limit 0.1 jika |V + 55| < 1e-7. */`
  - `/* Satu langkah RK4 untuk sistem PDB HH; memperbarui y di tempat. */`
- Contoh komentar yang dilarang:
  - `/* Di sini saya menambahkan fungsi alpha_n untuk menghindari NaN pada rumus soal. */`
  - `/* Tambahkan i sebesar 1 */`

## Struktur Folder
- `src/`    : kode sumber C89 (`.c`) dan skrip plotting grafik (opsional)
- `data/`   : output CSV hasil perhitungan program C
- `plots/`  : grafik hasil visualisasi (`.png`/`.pdf`)
- `report/` : naskah dan PDF laporan (maksimum 15 halaman di luar lampiran)
- `slides/` : materi presentasi
- `refs/`   : PDF soal dan dokumen referensi

## Parameter Model (Eq 1-10)
- `C_M = 1.0` uF/cm^2
- `g_Na_bar = 120.0` mS/cm^2
- `g_K_bar = 36.0` mS/cm^2
- `g_L_bar = 0.3` mS/cm^2
- `E_Na = 50.0` mV
- `E_K = -77.0` mV
- `E_L = -54.4` mV
- Satuan: waktu dalam `ms`, tegangan dalam `mV`, arus dalam `uA/cm^2`.

## Kontrak Variabel & Nama Fungsi
- `#define NVAR 4`
- Urutan array keadaan: `y[0] = V`, `y[1] = n`, `y[2] = m`, `y[3] = h`
- Fungsi wajib/disarankan:
  - `alpha_n`, `beta_n`, `alpha_m`, `beta_m`, `alpha_h`, `beta_h`
  - `I_stim(double t)`
  - `hh_rhs(double t, const double y[], double dydt[])`
  - `euler_step(double t, double y[], double dt)`
  - `rk4_step(double t, double y[], double dt)`
  - `F_rest(double V)`, `dF_rest(double V)` (turunan beda terpusat)
  - `bisection(double a, double b, double tol, int maxit)`
  - `newton(double x0, double tol, int maxit)`

## Spesifikasi Tugas
1. Bagian A: hitung `n_inf`, `m_inf`, `h_inf`, `tau_n`, `tau_m`, `tau_h` untuk `V` dari -100 mV sampai 50 mV dengan langkah 0.5 mV. Tangani singularitas 0/0:
   - Jika `|V + 55.0| < 1e-7`, gunakan `alpha_n = 0.1`.
   - Jika `|V + 40.0| < 1e-7`, gunakan `alpha_m = 1.0`.
   Simpan hasil ke `data/`.
2. Bagian B: cari `V_rest` akar `F(V) = 0` (Eq 17) dengan biseksi di `[-80, -50]` mV (tol `1e-6` mV) dan Newton-Raphson dari tebakan awal `-70` mV (tol `1e-6` mV). Catat jumlah iterasi kedua metode, lalu hitung kondisi awal `V0 = V_rest`, `n0 = n_inf(V_rest)`, `m0 = m_inf(V_rest)`, `h0 = h_inf(V_rest)`.
3. Bagian C: mulai dari kondisi awal Bagian B, berikan `I_stim = 10` uA/cm^2 pada `5 <= t < 6` ms (di luar itu `0`). Simulasikan `0 <= t <= 30` ms dengan `dt = 0.01` ms dan `t_k = k * dt` (bukan penjumlahan `dt` berulang). Selesaikan dengan Euler dan RK4, lalu simpan `t`, `V`, `n`, `m`, `h`, `g_Na`, `g_K` (dengan `g_Na = g_Na_bar * m^3 * h` dan `g_K = g_K_bar * n^4`) ke CSV di `data/`.

## Output Data & Grafik
- Semua perhitungan numerik wajib dijalankan oleh program C dan disimpan ke CSV.
- Pembuatan grafik boleh memakai Python, gnuplot, atau spreadsheet.