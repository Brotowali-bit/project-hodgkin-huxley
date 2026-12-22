/* Project akhir Metode Numerik: simulasi model Hodgkin-Huxley dalam C89.
   Bagian A menghitung nilai tunak dan konstanta waktu gerbang, Bagian B mencari
   potensial istirahat, Bagian C menyimulasikan potensial aksi dengan Euler dan RK4.
   Jalankan dari folder utama repo karena hasil ditulis ke data/. */
#include <stdio.h>
#include <stdlib.h>
#include <math.h>

/* Jumlah variabel keadaan: y[0] = V, y[1] = n, y[2] = m, y[3] = h. */
#define NVAR 4
/* Parameter model: CM dalam uF/cm^2, konduktansi dalam mS/cm^2, potensial balik dalam mV. */
#define CM 1.0
#define GNA_BAR 120.0
#define GK_BAR 36.0
#define GL_BAR 0.3
#define ENA 50.0
#define EK (-77.0)
#define EL (-54.4)
/* Jarak ke titik 0/0 (mV) yang dianggap sudah tepat di titik itu. */
#define SING_TOL 1e-7
/* Bagian A: grid V = A_VMIN + A_DV * k untuk k = 0 sampai A_NSTEPS. */
#define A_VMIN (-100.0)
#define A_DV 0.5
#define A_NSTEPS 300
/* Bagian B: selang biseksi, tebakan awal Newton, toleransi, dan langkah beda terpusat (mV). */
#define B_A (-80.0)
#define B_B (-50.0)
#define B_X0 (-70.0)
#define B_TOL 1e-6
#define B_DV 1e-5
#define B_DF_MIN 1e-14
#define B_MAXIT 100
/* Bagian C: langkah waktu (ms), jumlah langkah, dan pulsa stimulus (ms, uA/cm^2). */
#define C_DT 0.01
#define C_NSTEPS 3000
#define C_T_ON 5.0
#define C_T_OFF 6.0
#define C_I_AMP 10.0

double alpha_n(double V);
double beta_n(double V);
double alpha_m(double V);
double beta_m(double V);
double alpha_h(double V);
double beta_h(double V);
double n_inf(double V);
double m_inf(double V);
double h_inf(double V);
double tau_n(double V);
double tau_m(double V);
double tau_h(double V);
int run_bagian_a(const char *filename);

double F_rest(double V);
double dF_rest(double V);
double bisection(double a, double b, double tol, int maxit, int *iter);
double newton(double x0, double tol, int maxit, int *iter);
int run_bagian_b(const char *filename, double y0[NVAR]);

double g_Na(double m, double h);
double g_K(double n);
double I_stim(double t);
void hh_rhs(double t, const double y[], double dydt[]);
void euler_step(double t, double y[], double dt);
void rk4_step(double t, double y[], double dt);
int run_bagian_c(const char *filename, const double y0[NVAR], int metode,
                 double *v_peak, double *t_peak);

/* Berkas log iterasi Bagian B. Dibuat global supaya bisection() dan newton()
   tetap memakai parameter yang disepakati di kontrak tim. */
static FILE *b_log_fp = NULL;

/* Program utama: jalankan Bagian A, B, dan C berurutan, lalu cetak ringkasan untuk dicek. */
int main(void)
{
    int i;
    int idx_cek[6] = { 89, 90, 91, 119, 120, 121 };
    double V;
    double y0[NVAR];
    double vp_eu;
    double tp_eu;
    double vp_rk;
    double tp_rk;

    if (run_bagian_a("data/bagian_a.csv") != 0) {
        return EXIT_FAILURE;
    }

    printf("Bagian A tersimpan di data/bagian_a.csv (%d titik).\n", A_NSTEPS + 1);
    printf("Verifikasi sekitar singularitas V = -55 mV dan V = -40 mV:\n");
    printf("V,n_inf,m_inf,h_inf,tau_n,tau_m,tau_h\n");

    for (i = 0; i < 6; i++) {
        V = A_VMIN + A_DV * (double)idx_cek[i];
        printf("%.6f,%.10f,%.10f,%.10f,%.10f,%.10f,%.10f\n",
               V, n_inf(V), m_inf(V), h_inf(V),
               tau_n(V), tau_m(V), tau_h(V));
    }

    printf("\n");
    if (run_bagian_b("data/bagian_b_iterasi.csv", y0) != 0) {
        return EXIT_FAILURE;
    }

    printf("\n");
    if (run_bagian_c("data/bagian_c_euler.csv", y0, 0, &vp_eu, &tp_eu) != 0) {
        return EXIT_FAILURE;
    }
    if (run_bagian_c("data/bagian_c_rk4.csv", y0, 1, &vp_rk, &tp_rk) != 0) {
        return EXIT_FAILURE;
    }
    printf("Bagian C tersimpan di data/bagian_c_euler.csv dan data/bagian_c_rk4.csv (%d titik).\n",
           C_NSTEPS + 1);
    printf("Euler : V puncak = %.6f mV pada t = %.2f ms\n", vp_eu, tp_eu);
    printf("RK4   : V puncak = %.6f mV pada t = %.2f ms\n", vp_rk, tp_rk);
    printf("Selisih V puncak |Euler - RK4| = %.6f mV\n", fabs(vp_eu - vp_rk));

    return EXIT_SUCCESS;
}

/* Laju buka gerbang n (Eq 5), 1/ms. Di V = -55 mV rumusnya 0/0, jadi dipakai limitnya, 0.1. */
double alpha_n(double V)
{
    double u;

    u = V + 55.0;
    /* Nilai limit ini didapat dari aturan L'Hopital. */
    if (fabs(u) < SING_TOL) {
        return 0.1;
    }
    return 0.01 * u / (1.0 - exp(-u / 10.0));
}

/* Laju tutup gerbang n (Eq 6), 1/ms. */
double beta_n(double V)
{
    return 0.125 * exp(-(V + 65.0) / 80.0);
}

/* Laju buka gerbang m (Eq 7), 1/ms. Di V = -40 mV rumusnya 0/0, jadi dipakai limitnya, 1.0. */
double alpha_m(double V)
{
    double u;

    u = V + 40.0;
    /* Nilai limit ini didapat dari aturan L'Hopital. */
    if (fabs(u) < SING_TOL) {
        return 1.0;
    }
    return 0.1 * u / (1.0 - exp(-u / 10.0));
}

/* Laju tutup gerbang m (Eq 8), 1/ms. */
double beta_m(double V)
{
    return 4.0 * exp(-(V + 65.0) / 18.0);
}

/* Laju buka gerbang h (Eq 9), 1/ms. Gerbang h menutup kanal Na+ saat depolarisasi. */
double alpha_h(double V)
{
    return 0.07 * exp(-(V + 65.0) / 20.0);
}

/* Laju tutup gerbang h (Eq 10), 1/ms. */
double beta_h(double V)
{
    return 1.0 / (1.0 + exp(-(V + 35.0) / 10.0));
}

/* Nilai tunak n_inf(V) (Eq 11): bukaan yang dituju gerbang n kalau V ditahan tetap. */
double n_inf(double V)
{
    double a;
    double b;

    a = alpha_n(V);
    b = beta_n(V);
    return a / (a + b);
}

/* Konstanta waktu tau_n(V) (Eq 12), ms: seberapa lama n mendekati n_inf. */
double tau_n(double V)
{
    return 1.0 / (alpha_n(V) + beta_n(V));
}

/* Nilai tunak m_inf(V) (Eq 13), tanpa satuan. */
double m_inf(double V)
{
    double a;
    double b;

    a = alpha_m(V);
    b = beta_m(V);
    return a / (a + b);
}

/* Konstanta waktu tau_m(V) (Eq 14), ms. */
double tau_m(double V)
{
    return 1.0 / (alpha_m(V) + beta_m(V));
}

/* Nilai tunak h_inf(V) (Eq 15), tanpa satuan. */
double h_inf(double V)
{
    double a;
    double b;

    a = alpha_h(V);
    b = beta_h(V);
    return a / (a + b);
}

/* Konstanta waktu tau_h(V) (Eq 16), ms. */
double tau_h(double V)
{
    return 1.0 / (alpha_h(V) + beta_h(V));
}

/* Bagian A: hitung nilai tunak dan tau untuk V = -100 sampai 50 mV (langkah 0.5 mV),
   lalu tulis ke CSV. Mengembalikan 0 kalau berhasil. */
int run_bagian_a(const char *filename)
{
    FILE *fp;
    int k;
    int invalid;
    double V;
    double ni;
    double mi;
    double hi;
    double tn;
    double tm;
    double th;

    fp = fopen(filename, "w");
    if (fp == NULL) {
        fprintf(stderr, "Gagal membuka file output: %s\n", filename);
        return -1;
    }

    fprintf(fp, "V,n_inf,m_inf,h_inf,tau_n,tau_m,tau_h\n");

    invalid = 0;
    for (k = 0; k <= A_NSTEPS; k++) {
        /* V dihitung dari indeks bulat k supaya -55 dan -40 mV kena tepat,
           tanpa galat pembulatan yang menumpuk. */
        V = A_VMIN + A_DV * (double)k;
        ni = n_inf(V);
        mi = m_inf(V);
        hi = h_inf(V);
        tn = tau_n(V);
        tm = tau_m(V);
        th = tau_h(V);

        /* Bentuk !(...) ini ikut menolak NaN, karena C89 belum punya isnan(). */
        if (!(ni >= 0.0 && ni <= 1.0) ||
            !(mi >= 0.0 && mi <= 1.0) ||
            !(hi >= 0.0 && hi <= 1.0) ||
            !(tn > 0.0 && tn < 1e300) ||
            !(tm > 0.0 && tm < 1e300) ||
            !(th > 0.0 && th < 1e300)) {
            fprintf(stderr, "Nilai tidak valid pada V = %.6f mV\n", V);
            invalid = 1;
        }

        fprintf(fp, "%.6f,%.10f,%.10f,%.10f,%.10f,%.10f,%.10f\n",
                V, ni, mi, hi, tn, tm, th);
    }

    if (fclose(fp) != 0) {
        fprintf(stderr, "Gagal menutup file output: %s\n", filename);
        return -1;
    }

    if (invalid != 0) {
        return -1;
    }

    return 0;
}

/* F(V) dari Eq 17, uA/cm^2: arus ion total saat semua gerbang di nilai tunaknya dan
   I_stim = 0. Akarnya adalah potensial istirahat V_rest. */
double F_rest(double V)
{
    double ni;
    double mi;
    double hi;

    ni = n_inf(V);
    mi = m_inf(V);
    hi = h_inf(V);

    return -GNA_BAR * mi * mi * mi * hi * (V - ENA)
           - GK_BAR * ni * ni * ni * ni * (V - EK)
           - GL_BAR * (V - EL);
}

/* Turunan F'(V) lewat beda terpusat dengan langkah B_DV mV, satuannya uA/(cm^2*mV). */
double dF_rest(double V)
{
    /* Namanya dv, bukan h, supaya tidak tertukar dengan gerbang h. */
    double dv;

    dv = B_DV;
    return (F_rest(V + dv) - F_rest(V - dv)) / (2.0 * dv);
}

/* Biseksi untuk F_rest(V) = 0 pada selang [a, b]. Jumlah iterasi ditulis ke *iter (-1 kalau gagal). */
double bisection(double a, double b, double tol, int maxit, int *iter)
{
    int k;
    double fa;
    double fb;
    double c;
    double fc;
    double err;

    if (iter != NULL) {
        *iter = -1;
    }

    if (!(tol > 0.0) || maxit <= 0 || !(a < b)) {
        fprintf(stderr, "Parameter biseksi tidak valid.\n");
        return 0.0;
    }

    fa = F_rest(a);
    fb = F_rest(b);
    /* Ditulis !(fa * fb < 0.0) supaya kasus NaN ikut ditolak. */
    if (!(fa * fb < 0.0)) {
        fprintf(stderr, "Biseksi gagal: F(a) * F(b) harus negatif.\n");
        return 0.0;
    }

    c = 0.5 * (a + b);
    for (k = 1; k <= maxit; k++) {
        c = 0.5 * (a + b);
        fc = F_rest(c);
        err = 0.5 * (b - a);

        if (b_log_fp != NULL) {
            fprintf(b_log_fp, "bisection,%d,%.10f,%.10e,%.10e\n",
                    k, c, fc, err);
        }

        if (err < tol || fabs(fc) == 0.0) {
            if (iter != NULL) {
                *iter = k;
            }
            return c;
        }

        if (fa * fc < 0.0) {
            b = c;
        } else {
            a = c;
            fa = fc;
        }
    }

    fprintf(stderr, "Biseksi tidak konvergen dalam %d iterasi.\n", maxit);
    return c;
}

/* Newton-Raphson untuk F_rest(V) = 0 mulai dari x0. Jumlah iterasi ditulis ke *iter (-1 kalau gagal). */
double newton(double x0, double tol, int maxit, int *iter)
{
    int k;
    double x;
    double x_new;
    double fx;
    double dfx;
    double f_new;
    double err;

    if (iter != NULL) {
        *iter = -1;
    }

    if (!(tol > 0.0) || maxit <= 0) {
        fprintf(stderr, "Parameter Newton-Raphson tidak valid.\n");
        return x0;
    }

    x = x0;
    for (k = 1; k <= maxit; k++) {
        fx = F_rest(x);
        dfx = dF_rest(x);

        /* Berhenti kalau turunan hampir nol atau NaN, supaya tidak membagi dengan nol. */
        if (!(fabs(dfx) >= B_DF_MIN)) {
            fprintf(stderr, "Newton-Raphson gagal: |F'(V)| terlalu kecil pada iterasi %d.\n", k);
            return x;
        }

        x_new = x - fx / dfx;
        f_new = F_rest(x_new);
        err = fabs(x_new - x);

        if (!(x_new > -1e300 && x_new < 1e300) ||
            !(f_new > -1e300 && f_new < 1e300)) {
            fprintf(stderr, "Newton-Raphson menghasilkan nilai tak berhingga pada iterasi %d.\n", k);
            return x;
        }

        if (b_log_fp != NULL) {
            fprintf(b_log_fp, "newton,%d,%.10f,%.10e,%.10e\n",
                    k, x_new, f_new, err);
        }

        if (err < tol) {
            if (iter != NULL) {
                *iter = k;
            }
            return x_new;
        }

        x = x_new;
    }

    fprintf(stderr, "Newton-Raphson tidak konvergen dalam %d iterasi.\n", maxit);
    return x;
}

/* Bagian B: jalankan biseksi dan Newton, simpan log iterasinya ke CSV, lalu isi kondisi
   awal y0[0..3]. Mengembalikan 0 kalau berhasil. */
int run_bagian_b(const char *filename, double y0[NVAR])
{
    FILE *fp;
    int iter_bis;
    int iter_new;
    double v_bis;
    double v_new;
    double f_bis;
    double f_new;

    fp = fopen(filename, "w");
    if (fp == NULL) {
        fprintf(stderr, "Gagal membuka file output: %s\n", filename);
        return -1;
    }

    fprintf(fp, "metode,iterasi,V_est,F_val,err_est\n");

    b_log_fp = fp;
    v_bis = bisection(B_A, B_B, B_TOL, B_MAXIT, &iter_bis);
    v_new = newton(B_X0, B_TOL, B_MAXIT, &iter_new);
    b_log_fp = NULL;

    if (fclose(fp) != 0) {
        fprintf(stderr, "Gagal menutup file output: %s\n", filename);
        return -1;
    }

    if (iter_bis <= 0 || iter_new <= 0) {
        fprintf(stderr, "Pencarian akar Bagian B gagal.\n");
        return -1;
    }

    f_bis = F_rest(v_bis);
    f_new = F_rest(v_new);

    /* Hasil Newton dipakai sebagai V0 karena residu F-nya lebih kecil daripada hasil biseksi. */
    y0[0] = v_new;
    y0[1] = n_inf(v_new);
    y0[2] = m_inf(v_new);
    y0[3] = h_inf(v_new);

    if (!(y0[0] > -1e300 && y0[0] < 1e300) ||
        !(y0[1] >= 0.0 && y0[1] <= 1.0) ||
        !(y0[2] >= 0.0 && y0[2] <= 1.0) ||
        !(y0[3] >= 0.0 && y0[3] <= 1.0)) {
        fprintf(stderr, "Kondisi awal Bagian B tidak valid.\n");
        return -1;
    }

    printf("Bagian B tersimpan di %s.\n", filename);
    printf("Biseksi        : V_rest = %.10f mV, F(V_rest) = %.10e, iterasi = %d\n",
           v_bis, f_bis, iter_bis);
    printf("Newton-Raphson : V_rest = %.10f mV, F(V_rest) = %.10e, iterasi = %d\n",
           v_new, f_new, iter_new);
    printf("Selisih |V_bis - V_new| = %.10e mV\n", fabs(v_bis - v_new));
    printf("Kondisi awal terkunci (urutan y[0]=V, y[1]=n, y[2]=m, y[3]=h):\n");
    printf("V0 = %.10f mV\n", y0[0]);
    printf("n0 = %.10f\n", y0[1]);
    printf("m0 = %.10f\n", y0[2]);
    printf("h0 = %.10f\n", y0[3]);

    return 0;
}

/* Konduktansi Na+ sesaat, g_Na = GNA_BAR * m^3 * h (Eq 1), mS/cm^2. */
double g_Na(double m, double h)
{
    return GNA_BAR * m * m * m * h;
}

/* Konduktansi K+ sesaat, g_K = GK_BAR * n^4 (Eq 1), mS/cm^2. */
double g_K(double n)
{
    return GK_BAR * n * n * n * n;
}

/* Pulsa arus stimulus, uA/cm^2: bernilai C_I_AMP saat 5 <= t < 6 ms dan 0 di luar itu. */
double I_stim(double t)
{
    /* Batas digeser 1e-12 ms supaya t = k * dt yang sedikit meleset karena pembulatan
       tetap jatuh di sisi yang benar. */
    if (t >= C_T_ON - 1e-12 && t < C_T_OFF - 1e-12) {
        return C_I_AMP;
    }
    return 0.0;
}

/* Ruas kanan sistem HH (Eq 1-4): dari keadaan y = {V, n, m, h} pada waktu t, hitung turunannya ke dydt. */
void hh_rhs(double t, const double y[], double dydt[])
{
    double V;
    double n;
    double m;
    double h;
    double i_na;
    double i_k;
    double i_l;

    V = y[0];
    n = y[1];
    m = y[2];
    h = y[3];

    i_na = g_Na(m, h) * (V - ENA);
    i_k = g_K(n) * (V - EK);
    i_l = GL_BAR * (V - EL);

    dydt[0] = (I_stim(t) - i_na - i_k - i_l) / CM;
    dydt[1] = alpha_n(V) * (1.0 - n) - beta_n(V) * n;
    dydt[2] = alpha_m(V) * (1.0 - m) - beta_m(V) * m;
    dydt[3] = alpha_h(V) * (1.0 - h) - beta_h(V) * h;
}

/* Satu langkah Euler eksplisit; isi y langsung diganti dengan keadaan berikutnya. */
void euler_step(double t, double y[], double dt)
{
    int i;
    double f[NVAR];

    hh_rhs(t, y, f);
    for (i = 0; i < NVAR; i++) {
        y[i] += dt * f[i];
    }
}

/* Satu langkah RK4 klasik; isi y langsung diganti. I_stim di keempat tahap diambil pada waktu t. */
void rk4_step(double t, double y[], double dt)
{
    int i;
    double k1[NVAR];
    double k2[NVAR];
    double k3[NVAR];
    double k4[NVAR];
    double ytmp[NVAR];

    /* Di hh_rhs, t hanya dipakai untuk I_stim. Tepi pulsa (5 dan 6 ms) tepat berada di
       grid t_k, jadi arusnya tetap sepanjang satu langkah. Kalau k2 sampai k4 membaca arus
       di t + dt/2 atau t + dt, langkah di tepi pulsa memakai arus yang salah dan RK4 hanya
       teliti orde 1. */
    hh_rhs(t, y, k1);
    for (i = 0; i < NVAR; i++) {
        ytmp[i] = y[i] + 0.5 * dt * k1[i];
    }
    hh_rhs(t, ytmp, k2);
    for (i = 0; i < NVAR; i++) {
        ytmp[i] = y[i] + 0.5 * dt * k2[i];
    }
    hh_rhs(t, ytmp, k3);
    for (i = 0; i < NVAR; i++) {
        ytmp[i] = y[i] + dt * k3[i];
    }
    hh_rhs(t, ytmp, k4);
    for (i = 0; i < NVAR; i++) {
        y[i] += dt / 6.0 * (k1[i] + 2.0 * k2[i] + 2.0 * k3[i] + k4[i]);
    }
}

/* Bagian C: simulasi 0-30 ms dengan Euler (metode 0) atau RK4 (metode 1), tulis CSV,
   dan catat puncak V. Mengembalikan 0 kalau berhasil. */
int run_bagian_c(const char *filename, const double y0[NVAR], int metode,
                 double *v_peak, double *t_peak)
{
    FILE *fp;
    int i;
    int k;
    double t;
    double y[NVAR];

    fp = fopen(filename, "w");
    if (fp == NULL) {
        fprintf(stderr, "Gagal membuka file output: %s\n", filename);
        return -1;
    }

    /* Kerja di salinan y0 supaya Euler dan RK4 mulai dari kondisi awal yang sama. */
    for (i = 0; i < NVAR; i++) {
        y[i] = y0[i];
    }

    *v_peak = y[0];
    *t_peak = 0.0;
    fprintf(fp, "t,I_stim,V,n,m,h,g_Na,g_K\n");

    for (k = 0; k <= C_NSTEPS; k++) {
        /* t dihitung dari k * dt, bukan t += dt, supaya tepi pulsa 5 dan 6 ms tidak bergeser. */
        t = (double)k * C_DT;
        fprintf(fp, "%.2f,%.1f,%.10f,%.10f,%.10f,%.10f,%.10f,%.10f\n",
                t, I_stim(t), y[0], y[1], y[2], y[3], g_Na(y[2], y[3]), g_K(y[1]));

        if (y[0] > *v_peak) {
            *v_peak = y[0];
            *t_peak = t;
        }
        if (!(y[0] > -1e6 && y[0] < 1e6)) {
            fprintf(stderr, "Simulasi tidak stabil pada t = %.2f ms.\n", t);
            fclose(fp);
            return -1;
        }
        if (k == C_NSTEPS) {
            break;
        }

        if (metode == 0) {
            euler_step(t, y, C_DT);
        } else {
            rk4_step(t, y, C_DT);
        }
    }

    if (fclose(fp) != 0) {
        fprintf(stderr, "Gagal menutup file output: %s\n", filename);
        return -1;
    }
    return 0;
}
