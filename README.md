# Simulasi Numerik Model Hodgkin-Huxley

Project akhir mata kuliah Metode Numerik. Di repo ini aku mengimplementasikan simulasi model Hodgkin-Huxley (space-clamped) menggunakan bahasa C standar C89 tanpa pustaka numerik eksternal.

## Isi Tugas

- Bagian A: menghitung nilai tunak (n_inf, m_inf, h_inf) dan konstanta waktu (tau_n, tau_m, tau_h) untuk V dari -100 mV sampai 50 mV dengan langkah 0.5 mV, lalu membuat grafiknya.
- Bagian B: mencari potensial istirahat V_rest dari persamaan F(V) = 0 memakai metode biseksi pada [-80, -50] mV dan Newton-Raphson dari tebakan awal -70 mV dengan toleransi 1e-6 mV, mencatat dan membandingkan jumlah iterasinya, lalu menentukan kondisi awal V0, n0, m0, h0.
- Bagian C: simulasi potensial aksi untuk 0 <= t <= 30 ms mulai dari kondisi awal Bagian B, dengan pulsa arus I_stim = 10 uA/cm^2 pada 5 <= t < 6 ms (di luar selang itu 0) dan langkah dt = 0.01 ms memakai metode Euler dan RK4, lalu membuat grafik V(t), m(t), h(t), n(t), g_Na(t), dan g_K(t) serta membandingkan hasilnya.

## Aturan Bahasa C dan Implementasi

- Wajib pakai standar C89 murni, dikompilasi dengan -std=c89 -Wall -Wextra -pedantic.
- Header yang boleh dipakai hanya stdio.h, stdlib.h, dan math.h.
- Tidak boleh memakai pustaka numerik eksternal. Semua metode (biseksi, Newton-Raphson, Euler, RK4) ditulis sendiri.
- Semua deklarasi variabel ditaruh di awal blok { ... }. Tidak boleh pakai for (int i = 0; ...) atau VLA.
- Semua komentar pakai gaya C89 /* ... */, jangan pakai //.

## Aturan Komentar Kode

- Setiap fungsi wajib diberi satu komentar singkat tepat di atasnya (gaya /* ... */).
- Langsung tulis fungsi teknisnya: apa yang dihitung atau dilakukan, parameter penting bila perlu, nilai kembalian atau efek samping, serta satuan atau nomor persamaan.
- Tidak pakai komentar naratif, basa-basi, atau catatan perubahan seperti saya akan mengubah ini atau bagian ini diperbaiki agar.
- Di dalam isi fungsi, hanya komentari logika teknis yang tidak langsung kelihatan dari kode, misalnya pengaman singularitas 0/0 atau alasan t_k = k * dt. Baris yang sudah jelas seperti i++ atau return tidak usah dikomentari.
- Contoh yang dipakai: /* Laju aktivasi n (Eq 5), 1/ms; limit 0.1 jika |V + 55| < 1e-7. */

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
- Urutan array keadaan: y[0] = V, y[1] = n, y[2] = m, y[3] = h (sesuai urutan Eq 1-4).
- Nama fungsi yang disepakati:
  - alpha_n, beta_n, alpha_m, beta_m, alpha_h, beta_h
  - n_inf, m_inf, h_inf, tau_n, tau_m, tau_h
  - I_stim(double t)
  - hh_rhs(double t, const double y[], double dydt[])
  - euler_step(double t, double y[], double dt)
  - rk4_step(double t, double y[], double dt)
  - F_rest(double V) dan dF_rest(double V) dengan beda terpusat
  - bisection(double a, double b, double tol, int maxit)
  - newton(double x0, double tol, int maxit)

## Aturan Perhitungan dan Output

- Singularitas 0/0 di Bagian A: jika |V + 55.0| < 1e-7 pakai alpha_n = 0.1, dan jika |V + 40.0| < 1e-7 pakai alpha_m = 1.0 supaya tidak keluar NaN.
- Kondisi awal Bagian C diambil dari hasil Bagian B: V0 = V_rest, n0 = n_inf(V_rest), m0 = m_inf(V_rest), h0 = h_inf(V_rest).
- Waktu simulasi Bagian C dihitung dengan t_k = k * dt, bukan penjumlahan dt berulang kali, supaya awal dan akhir pulsa tetap pas.
- Konduktansi kanal dihitung dari g_Na = g_Na_bar * m^3 * h dan g_K = g_K_bar * n^4.
- Semua perhitungan numerik wajib dijalankan oleh program C dan hasilnya disimpan ke file CSV di folder data/.
- Grafik bebas dibuat pakai Python, gnuplot, atau spreadsheet dari file CSV tersebut.
- Luaran akhir: kode sumber .c yang rapi beserta cara kompilasi dan menjalankannya, laporan PDF maksimum 15 halaman di luar lampiran, dan presentasi dengan demo singkat menjalankan program.

## Susunan Folder

src/    - kode sumber C89 (hodgkin_huxley.c) dan skrip grafik kalau pakai Python
data/   - output CSV dari program C
plots/  - gambar grafik hasil olahan CSV
report/ - naskah dan file PDF laporan
slides/ - file presentasi
refs/   - PDF soal dan referensi

## Cara Kompilasi dan Menjalankan

Jalankan dari folder utama project:

gcc -std=c89 -Wall -Wextra -pedantic -O2 src/hodgkin_huxley.c -o hh_sim.exe -lm
.\hh_sim.exe

Kalau di Linux atau macOS:

gcc -std=c89 -Wall -Wextra -pedantic -O2 src/hodgkin_huxley.c -o hh_sim -lm
./hh_sim

## Catatan

- Satuan konduktansi maksimum di tabel soal tertulis ms/cm^2, maksud sebenarnya mS/cm^2 (milisiemens per sentimeter persegi).
- Di PDF juga ada sedikit salah ketik penulisan seperti g_l dengan g_L serta spasi atau tanda kurung pada contoh kerangka kode (misalnya euler step dan const double y()). Di kode asli tetap pakai penamaan C89 yang valid.