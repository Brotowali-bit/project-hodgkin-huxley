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

src/    - kode sumber C89 (hodgkin_huxley.c) dan skrip grafik kalau pakai Python
data/   - output CSV hasil perhitungan program C
plots/  - grafik hasil visualisasi (.png atau .pdf, minimal 300 dpi)
report/ - naskah dan file PDF laporan (maksimum 15 halaman di luar lampiran)
slides/ - materi presentasi
refs/   - PDF soal dan dokumen referensi

## Konstanta dan Parameter Model (Eq 1-10)

Definisikan dengan #define:
- NVAR = 4
- CM = 1.0 (uF/cm^2)
- GNA_BAR = 120.0 (mS/cm^2)
- GK_BAR = 36.0 (mS/cm^2)
- GL_BAR = 0.3 (mS/cm^2)
- ENA = 50.0 (mV)
- EK = -77.0 (mV)
- EL = -54.4 (mV)

Satuan selama simulasi: waktu dalam ms, tegangan dalam mV, arus dalam uA/cm^2.

## Persamaan Model (Eq 1-17)

Sistem PDB (Eq 1-4):
- dV/dt = (I_stim(t) - g_Na * (V - ENA) - g_K * (V - EK) - GL_BAR * (V - EL)) / CM
  dengan g_Na = GNA_BAR * m * m * m * h dan g_K = GK_BAR * n * n * n * n
- dn/dt = alpha_n(V) * (1.0 - n) - beta_n(V) * n
- dm/dt = alpha_m(V) * (1.0 - m) - beta_m(V) * m
- dh/dt = alpha_h(V) * (1.0 - h) - beta_h(V) * h

Fungsi laju gerbang (Eq 5-10), satuan 1/ms:
- alpha_n(V) = 0.01 * (V + 55.0) / (1.0 - exp(-(V + 55.0) / 10.0)); jika fabs(V + 55.0) < 1e-7 kembalikan 0.1
- beta_n(V)  = 0.125 * exp(-(V + 65.0) / 80.0)
- alpha_m(V) = 0.1 * (V + 40.0) / (1.0 - exp(-(V + 40.0) / 10.0)); jika fabs(V + 40.0) < 1e-7 kembalikan 1.0
- beta_m(V)  = 4.0 * exp(-(V + 65.0) / 18.0)
- alpha_h(V) = 0.07 * exp(-(V + 65.0) / 20.0)
- beta_h(V)  = 1.0 / (1.0 + exp(-(V + 35.0) / 10.0))

Nilai tunak dan konstanta waktu (Eq 11-16), untuk x = n, m, h:
- x_inf(V) = alpha_x(V) / (alpha_x(V) + beta_x(V))
- tau_x(V) = 1.0 / (alpha_x(V) + beta_x(V)) (ms)

Persamaan potensial istirahat (Eq 17):
- F(V) = -GNA_BAR * m_inf(V)^3 * h_inf(V) * (V - ENA) - GK_BAR * n_inf(V)^4 * (V - EK) - GL_BAR * (V - EL) = 0

## Kontrak Variabel dan Nama Fungsi

- Urutan array keadaan: y[0] = V, y[1] = n, y[2] = m, y[3] = h (urutan Eq 1-4).
- Laju gerbang: alpha_n(V), beta_n(V), alpha_m(V), beta_m(V), alpha_h(V), beta_h(V).
- Nilai tunak dan konstanta waktu: n_inf(V), m_inf(V), h_inf(V), tau_n(V), tau_m(V), tau_h(V).
- Konduktansi helper (perkalian langsung, tanpa pow): g_Na(m, h), g_K(n).
- Bagian A: run_bagian_a(const char *filename).
- Bagian B: F_rest(double V), dF_rest(double V), bisection(double a, double b, double tol, int maxit, int *iter), newton(double x0, double tol, int maxit, int *iter).
- Bagian C: I_stim(double t), hh_rhs(double t, const double y[], double dydt[]), euler_step(double t, double y[], double dt), rk4_step(double t, double y[], double dt), run_bagian_c(...).

## Format File CSV

- data/bagian_a.csv
  header: V,n_inf,m_inf,h_inf,tau_n,tau_m,tau_h
- data/bagian_b_iterasi.csv
  header: metode,iterasi,V_est,F_val,err_est
- data/bagian_c_euler.csv dan data/bagian_c_rk4.csv
  header: t,I_stim,V,n,m,h,g_Na,g_K

## Spesifikasi Tugas dan Verifikasi

1. Bagian A:
   - Hitung nilai tunak dan konstanta waktu untuk indeks bulat k = 0 sampai 300 dengan V = -100.0 + 0.5 * k (301 titik, tepat mengenai -55.0 di k = 90 dan -40.0 di k = 120).
   - Simpan ke data/bagian_a.csv dengan format %.6f untuk V dan %.10f untuk nilai tunak serta tau.
   - Periksa hasil fopen; jika gagal, cetak error ke stderr dan hentikan dengan status non-nol.
   - Cetak verifikasi V = -55.5, -55.0, -54.5 dan V = -40.5, -40.0, -39.5 ke terminal.
   - Pastikan tidak ada NaN atau inf, n_inf/m_inf/h_inf di [0, 1], dan tau_n/tau_m/tau_h > 0.

2. Bagian B:
   - Implementasikan F_rest(V) dengan memanggil n_inf(V), m_inf(V), dan h_inf(V) yang sudah dibuat.
   - Implementasikan dF_rest(V) memakai beda terpusat (F(V + dv) - F(V - dv)) / (2 * dv) dengan dv = 1e-5 atau 1e-6 mV (jangan beri nama variabel dv sebagai h agar tidak rancu dengan gerbang h).
   - Metode biseksi pada [-80.0, -50.0] mV dengan tol = 1e-6 mV; validasi F(a) * F(b) < 0, berhenti saat 0.5 * (b - a) < tol atau fabs(fc) == 0.0, simpan jumlah iterasi ke *iter.
   - Metode Newton-Raphson dari x0 = -70.0 mV dengan tol = 1e-6 mV; beri pengaman fabs(dfx) < 1e-14, berhenti saat fabs(x_new - x) < tol, simpan jumlah iterasi ke *iter.
   - Catat log iterasi kedua metode ke data/bagian_b_iterasi.csv.
   - Hitung kondisi awal V0 = V_rest, n0 = n_inf(V_rest), m0 = m_inf(V_rest), h0 = h_inf(V_rest) dan cetak dengan presisi tinggi (%.10f).

3. Bagian C:
   - Mulai dari kondisi awal Bagian B (salin y0 ke array kerja y agar nilai awal tidak tertimpa saat ganti metode).
   - Pulsa arus I_stim(t) = 10.0 uA/cm^2 pada 5.0 <= t < 6.0 ms, di luar itu 0.0. Cek batas di k = 499, 500, 599, 600; jika selisih representasi IEEE 754 menggeser batas sekitar 1e-15, pertimbangkan toleransi 1e-12 dan catat alasannya di laporan.
   - Simulasikan 0 <= t <= 30.0 ms dengan dt = 0.01 ms (NSTEPS = 3000, 3001 titik data k = 0 sampai 3000).
   - Hitung waktu dengan t = k * dt, bukan t += dt.
   - Tulis baris keadaan saat t ke CSV sebelum memanggil euler_step atau rk4_step (kecuali di k = 3000).
   - Di rk4_step, gunakan array sementara ytmp agar isi y asli tidak berubah di tahap antara 2 sampai 4.
   - Simpan ke data/bagian_c_euler.csv dan data/bagian_c_rk4.csv.
   - Cetak metrik pembanding: V_max, t_peak, V_min, V(30), puncak g_Na, puncak g_K, dan selisih maksimum |V_Euler - V_RK4|.

## Aturan Output

- Semua perhitungan numerik wajib dijalankan oleh program C dan disimpan ke file CSV.
- Grafik boleh dibuat pakai Python, gnuplot, atau spreadsheet dari file CSV tersebut.
- Saat menguji perubahan kode C, selalu kompilasi dengan opsi -std=c89 -Wall -Wextra -pedantic dan pastikan nol warning, nol error, serta tidak ada nilai NaN atau inf.