# Simulasi Numerik Model Hodgkin-Huxley

Project akhir mata kuliah Metode Numerik. Di repo ini aku mengimplementasikan simulasi model Hodgkin-Huxley (space-clamped) menggunakan bahasa C standar C89 tanpa pustaka numerik eksternal.

## Isi Tugas

- Bagian A (25 poin): menghitung nilai tunak (n_inf, m_inf, h_inf) dan konstanta waktu (tau_n, tau_m, tau_h) untuk V dari -100 mV sampai 50 mV dengan langkah 0.5 mV, termasuk penanganan singularitas 0/0 di V = -55 mV dan V = -40 mV, lalu membuat grafiknya.
- Bagian B (25 poin): mencari potensial istirahat V_rest dari persamaan F(V) = 0 memakai metode biseksi pada [-80, -50] mV dan Newton-Raphson dari tebakan awal -70 mV dengan toleransi 1e-6 mV, mencatat dan membandingkan jumlah iterasinya, lalu menentukan kondisi awal V0, n0, m0, h0.
- Bagian C (50 poin): simulasi potensial aksi untuk 0 <= t <= 30 ms mulai dari kondisi awal Bagian B, dengan pulsa arus I_stim = 10 uA/cm^2 pada 5 <= t < 6 ms (di luar selang itu 0) dan langkah dt = 0.01 ms memakai metode Euler dan RK4, lalu membuat grafik V(t), m(t), h(t), n(t), g_Na(t), dan g_K(t) serta membandingkan hasilnya.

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
- Tidak pakai simbol hiasan seperti bintang berulang, panah, atau emoji di komentar kode maupun dokumentasi.
- Di dalam isi fungsi, hanya komentari logika teknis yang tidak langsung kelihatan dari kode, misalnya pengaman singularitas 0/0 atau alasan t_k = k * dt. Baris yang sudah jelas seperti i++ atau return tidak usah dikomentari.
- Contoh yang dipakai: /* Laju aktivasi n (Eq 5), 1/ms; limit 0.1 jika |V + 55| < 1e-7. */

## Konstanta dan Parameter Model (Eq 1-10)

- NVAR = 4
- CM = 1.0 uF/cm^2
- GNA_BAR = 120.0 mS/cm^2
- GK_BAR = 36.0 mS/cm^2
- GL_BAR = 0.3 mS/cm^2
- ENA = 50.0 mV
- EK = -77.0 mV
- EL = -54.4 mV
- Satuan selama simulasi: waktu dalam ms, tegangan dalam mV, arus dalam uA/cm^2.

## Persamaan yang Dipakai (Eq 1-17)

Sistem PDB (Eq 1-4):
- dV/dt = (I_stim(t) - g_Na * (V - ENA) - g_K * (V - EK) - GL_BAR * (V - EL)) / CM
  dengan g_Na = GNA_BAR * m * m * m * h dan g_K = GK_BAR * n * n * n * n
- dn/dt = alpha_n(V) * (1.0 - n) - beta_n(V) * n
- dm/dt = alpha_m(V) * (1.0 - m) - beta_m(V) * m
- dh/dt = alpha_h(V) * (1.0 - h) - beta_h(V) * h

Fungsi laju gerbang (Eq 5-10), satuan 1/ms:
- alpha_n(V) = 0.01 * (V + 55.0) / (1.0 - exp(-(V + 55.0) / 10.0)), limit 0.1 jika |V + 55.0| < 1e-7
- beta_n(V)  = 0.125 * exp(-(V + 65.0) / 80.0)
- alpha_m(V) = 0.1 * (V + 40.0) / (1.0 - exp(-(V + 40.0) / 10.0)), limit 1.0 jika |V + 40.0| < 1e-7
- beta_m(V)  = 4.0 * exp(-(V + 65.0) / 18.0)
- alpha_h(V) = 0.07 * exp(-(V + 65.0) / 20.0)
- beta_h(V)  = 1.0 / (1.0 + exp(-(V + 35.0) / 10.0))

Nilai tunak dan konstanta waktu (Eq 11-16), untuk x = n, m, h:
- x_inf(V) = alpha_x(V) / (alpha_x(V) + beta_x(V))
- tau_x(V) = 1.0 / (alpha_x(V) + beta_x(V))

Potensial istirahat (Eq 17):
- F(V) = -GNA_BAR * m_inf(V)^3 * h_inf(V) * (V - ENA) - GK_BAR * n_inf(V)^4 * (V - EK) - GL_BAR * (V - EL) = 0

## Kontrak Variabel dan Nama Fungsi

- Urutan array keadaan: y[0] = V, y[1] = n, y[2] = m, y[3] = h (sesuai urutan Eq 1-4).
- Fungsi laju gerbang: alpha_n(V), beta_n(V), alpha_m(V), beta_m(V), alpha_h(V), beta_h(V).
- Fungsi nilai tunak dan konstanta waktu: n_inf(V), m_inf(V), h_inf(V), tau_n(V), tau_m(V), tau_h(V).
- Helper konduktansi: g_Na(m, h), g_K(n) memakai perkalian langsung tanpa pow().
- Fungsi Bagian A: run_bagian_a(const char *filename).
- Fungsi Bagian B: F_rest(double V), dF_rest(double V) dengan beda terpusat, bisection(double a, double b, double tol, int maxit, int *iter), newton(double x0, double tol, int maxit, int *iter).
- Fungsi Bagian C: I_stim(double t), hh_rhs(double t, const double y[], double dydt[]), euler_step(double t, double y[], double dt), rk4_step(double t, double y[], double dt), run_bagian_c(...).

## Aturan Perhitungan dan Output CSV

- Bagian A disimpan ke data/bagian_a.csv dengan header:
  V,n_inf,m_inf,h_inf,tau_n,tau_m,tau_h
  Grid dihitung memakai indeks bulat k = 0 sampai 300, V = -100.0 + 0.5 * k (301 titik data, tepat mengenai -55.0 di k = 90 dan -40.0 di k = 120). Format %.6f untuk V dan %.10f untuk nilai tunak dan tau. Nilai di V = -55.5, -55.0, -54.5 serta -40.5, -40.0, -39.5 dicetak ke terminal untuk cek bebas NaN.
- Bagian B log iterasinya disimpan ke data/bagian_b_iterasi.csv dengan header:
  metode,iterasi,V_est,F_val,err_est
  Beda terpusat dF_rest memakai langkah dv = 1e-5 atau 1e-6 mV (hindari nama variabel h). Biseksi mengecek F(a) * F(b) < 0 dan berhenti saat 0.5 * (b - a) < tol atau |fc| == 0. Newton memberi pengaman |dfx| < 1e-14 dan berhenti saat |x_new - x| < tol. Kondisi awal V0, n0, m0, h0 dicetak dengan presisi %.10f.
- Bagian C disimpan ke data/bagian_c_euler.csv dan data/bagian_c_rk4.csv dengan header:
  t,I_stim,V,n,m,h,g_Na,g_K
  Ada 3000 langkah (3001 titik data, k = 0 sampai 3000) dengan t = k * dt agar batas pulsa 5 ms dan 6 ms tidak bergeser. Cek baris k = 499, 500, 599, 600; jika selisih representasi IEEE 754 mengganggu tepi pulsa, toleransi 1e-12 bisa dipakai dan dicatat di laporan. Array y0 disalin dulu sebelum dipakai Euler/RK4, dan rk4_step memakai array sementara ytmp.
  Catatan RK4: di setiap langkah, keempat tahap RK4 memakai arus I_stim(t_k) yang sama, yaitu nilai arus di awal langkah. Pulsa berbentuk kotak dan tepinya (5 ms dan 6 ms) tepat jatuh di titik grid, jadi arus memang konstan di dalam setiap langkah. Kalau tahap k4 membaca I_stim(t_k + dt), tepi pulsa ikut terbaca satu langkah lebih awal dan orde RK4 turun menjadi 1. Dengan arus ditahan per langkah, galat RK4 turun sekitar 16 kali setiap dt dibagi dua (orde 4).
- Semua perhitungan numerik wajib dijalankan oleh program C dan disimpan ke CSV. Grafik bebas dibuat pakai Python, gnuplot, atau spreadsheet dari CSV tersebut.
- Luaran akhir: kode sumber .c yang rapi beserta petunjuk kompilasi dan menjalankan program, laporan PDF maksimum 15 halaman di luar lampiran, dan presentasi dengan demo singkat menjalankan program.

## Susunan Folder

src/    - kode sumber C89 (hodgkin_huxley.c) dan skrip grafik kalau pakai Python
data/   - output CSV dari program C
plots/  - gambar grafik hasil olahan CSV (minimal 300 dpi)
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
