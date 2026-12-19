# Aturan Project: Simulasi Numerik Model Hodgkin-Huxley

## Aturan Bahasa C

- Wajib pakai standar C89 murni, dikompilasi dengan -std=c89 -Wall -Wextra -pedantic.
- Header yang boleh dipakai hanya stdio.h, stdlib.h, dan math.h.
- Jangan pakai pustaka numerik eksternal.
- Semua metode numerik (biseksi, Newton-Raphson, Euler, RK4) harus ditulis sendiri.
- Semua deklarasi variabel ditaruh di awal blok { ... }.
- Jangan pakai for (int i = 0; ...) atau VLA.
- Semua komentar pakai gaya C89 /* ... */, jangan pakai //.
- Perintah kompilasi standar: gcc -std=c89 -Wall -Wextra -pedantic -O2 src/hodgkin_huxley.c -o hh_sim.exe -lm

## Aturan Komentar Kode

- Setiap fungsi wajib diberi satu komentar singkat tepat di atasnya (gaya /* ... */).
- Langsung tulis tujuan teknis fungsi: apa yang dihitung atau dilakukan, parameter penting bila perlu, nilai kembalian atau efek samping, serta satuan atau nomor persamaan (misalnya Eq 5).
- Jangan menulis komentar naratif, basa-basi, atau catatan perubahan seperti saya akan mengubah ini atau bagian ini diperbaiki agar.
- Jangan pakai simbol hiasan seperti bintang berulang, panah, atau emoji di komentar kode maupun teks dokumentasi.
- Di dalam isi fungsi, cukup komentari logika teknis yang tidak langsung kelihatan dari kode (misalnya pengaman singularitas 0/0 atau alasan t_k = k * dt). Baris yang sudah jelas seperti i++, inisialisasi biasa, atau return tidak usah dikomentari.
- Contoh yang benar: /* Laju aktivasi n (Eq 5), 1/ms; limit 0.1 jika |V + 55| < 1e-7. */
- Contoh yang benar: /* Satu langkah RK4 untuk sistem PDB HH; memperbarui y di tempat. */
- Contoh yang dilarang: /* Di sini saya menambahkan fungsi alpha_n untuk menghindari NaN. */
- Contoh yang dilarang: /* Tambahkan i sebesar 1 */

## Aturan Penulisan Dokumentasi

- Untuk file teks seperti README atau catatan, tulis langsung dengan bahasa Indonesia yang sederhana dan jelas.
- Hindari tanda bintang untuk bold, backtick, emoji, panah, atau simbol hiasan lain yang tidak perlu.

## Susunan Folder

src/    - kode sumber C89 (.c) dan skrip grafik kalau pakai Python
data/   - output CSV hasil perhitungan program C
plots/  - grafik hasil visualisasi (.png atau .pdf)
report/ - naskah dan file PDF laporan (maksimum 15 halaman di luar lampiran)
slides/ - materi presentasi
refs/   - PDF soal dan dokumen referensi

## Parameter Model (Eq 1-10)

- C_M = 1.0 uF/cm^2
- g_Na_bar = 120.0 mS/cm^2
- g_K_bar = 36.0 mS/cm^2
- g_L_bar = 0.3 mS/cm^2
- E_Na = 50.0 mV
- E_K = -77.0 mV
- E_L = -54.4 mV
- Satuan selama simulasi: waktu dalam ms, tegangan dalam mV, arus dalam uA/cm^2.

## Kontrak Variabel dan Nama Fungsi

- NVAR = 4
- Urutan array keadaan: y[0] = V, y[1] = n, y[2] = m, y[3] = h (urutan Eq 1-4).
- Nama fungsi:
  - alpha_n, beta_n, alpha_m, beta_m, alpha_h, beta_h
  - n_inf, m_inf, h_inf, tau_n, tau_m, tau_h
  - I_stim(double t)
  - hh_rhs(double t, const double y[], double dydt[])
  - euler_step(double t, double y[], double dt)
  - rk4_step(double t, double y[], double dt)
  - F_rest(double V), dF_rest(double V) dengan turunan beda terpusat
  - bisection(double a, double b, double tol, int maxit)
  - newton(double x0, double tol, int maxit)

## Spesifikasi Tugas

1. Bagian A: hitung n_inf, m_inf, h_inf, tau_n, tau_m, dan tau_h untuk V dari -100 mV sampai 50 mV dengan langkah 0.5 mV. Tangani singularitas 0/0: jika |V + 55.0| < 1e-7 pakai alpha_n = 0.1, dan jika |V + 40.0| < 1e-7 pakai alpha_m = 1.0. Simpan hasil ke folder data/.
2. Bagian B: cari V_rest akar F(V) = 0 (Eq 17) dengan biseksi pada [-80, -50] mV (toleransi 1e-6 mV) dan Newton-Raphson dari tebakan awal -70 mV (toleransi 1e-6 mV). Catat jumlah iterasi kedua metode, lalu hitung kondisi awal V0 = V_rest, n0 = n_inf(V_rest), m0 = m_inf(V_rest), h0 = h_inf(V_rest).
3. Bagian C: mulai dari kondisi awal Bagian B, berikan I_stim = 10 uA/cm^2 pada 5 <= t < 6 ms (di luar itu 0). Simulasikan 0 <= t <= 30 ms dengan dt = 0.01 ms dan t_k = k * dt (bukan penjumlahan dt berulang). Selesaikan dengan Euler dan RK4, lalu simpan t, V, n, m, h, g_Na, dan g_K (g_Na = g_Na_bar * m^3 * h, g_K = g_K_bar * n^4) ke CSV di folder data/.

## Aturan Output

- Semua perhitungan numerik wajib dijalankan oleh program C dan disimpan ke file CSV.
- Grafik boleh dibuat pakai Python, gnuplot, atau spreadsheet dari file CSV tersebut.
- Saat menguji perubahan kode C, selalu kompilasi dengan opsi -std=c89 -Wall -Wextra -pedantic dan pastikan tidak ada warning atau nilai NaN.