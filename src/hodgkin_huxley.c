/* Simulasi numerik model Hodgkin-Huxley (C89) - Tahap 2A: Bagian A dan B. */
#include <stdio.h>
#include <stdlib.h>
#include <math.h>

#define NVAR 4
#define CM 1.0
#define GNA_BAR 120.0
#define GK_BAR 36.0
#define GL_BAR 0.3
#define ENA 50.0
#define EK (-77.0)
#define EL (-54.4)
#define SING_TOL 1e-7
#define A_VMIN (-100.0)
#define A_DV 0.5
#define A_NSTEPS 300
#define B_A (-80.0)
#define B_B (-50.0)
#define B_X0 (-70.0)
#define B_TOL 1e-6
#define B_DV 1e-5
#define B_DF_MIN 1e-14
#define B_MAXIT 100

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

/* Berkas log iterasi Bagian B agar tanda tangan fungsi sesuai kontrak tim. */
static FILE *b_log_fp = NULL;

/* Menjalankan Bagian A dan Bagian B, lalu mencetak ringkasan verifikasi. */
int main(void)
{
    int i;
    int idx_cek[6] = { 89, 90, 91, 119, 120, 121 };
    double V;
    double y0[NVAR];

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

    return EXIT_SUCCESS;
}

/* Laju aktivasi kanal K+ n (Eq 5), 1/ms; limit 0.1 jika |V + 55| < 1e-7. */
double alpha_n(double V)
{
    double u;

    u = V + 55.0;
    /* Hindari bentuk 0/0 pada V = -55 mV dengan limit L'Hopital. */
    if (fabs(u) < SING_TOL) {
        return 0.1;
    }
    return 0.01 * u / (1.0 - exp(-u / 10.0));
}

/* Laju penutupan kanal K+ n (Eq 6), 1/ms. */
double beta_n(double V)
{
    return 0.125 * exp(-(V + 65.0) / 80.0);
}

/* Laju aktivasi kanal Na+ m (Eq 7), 1/ms; limit 1.0 jika |V + 40| < 1e-7. */
double alpha_m(double V)
{
    double u;

    u = V + 40.0;
    /* Hindari bentuk 0/0 pada V = -40 mV dengan limit L'Hopital. */
    if (fabs(u) < SING_TOL) {
        return 1.0;
    }
    return 0.1 * u / (1.0 - exp(-u / 10.0));
}

/* Laju penutupan kanal Na+ m (Eq 8), 1/ms. */
double beta_m(double V)
{
    return 4.0 * exp(-(V + 65.0) / 18.0);
}

/* Laju pemulihan inaktivasi kanal Na+ h (Eq 9), 1/ms. */
double alpha_h(double V)
{
    return 0.07 * exp(-(V + 65.0) / 20.0);
}

/* Laju inaktivasi kanal Na+ h (Eq 10), 1/ms. */
double beta_h(double V)
{
    return 1.0 / (1.0 + exp(-(V + 35.0) / 10.0));
}

/* Nilai tunak gerbang n pada tegangan V (Eq 11), tak berdimensi. */
double n_inf(double V)
{
    double a;
    double b;

    a = alpha_n(V);
    b = beta_n(V);
    return a / (a + b);
}

/* Konstanta waktu gerbang n pada tegangan V (Eq 12), ms. */
double tau_n(double V)
{
    return 1.0 / (alpha_n(V) + beta_n(V));
}

/* Nilai tunak gerbang m pada tegangan V (Eq 13), tak berdimensi. */
double m_inf(double V)
{
    double a;
    double b;

    a = alpha_m(V);
    b = beta_m(V);
    return a / (a + b);
}

/* Konstanta waktu gerbang m pada tegangan V (Eq 14), ms. */
double tau_m(double V)
{
    return 1.0 / (alpha_m(V) + beta_m(V));
}

/* Nilai tunak gerbang h pada tegangan V (Eq 15), tak berdimensi. */
double h_inf(double V)
{
    double a;
    double b;

    a = alpha_h(V);
    b = beta_h(V);
    return a / (a + b);
}

/* Konstanta waktu gerbang h pada tegangan V (Eq 16), ms. */
double tau_h(double V)
{
    return 1.0 / (alpha_h(V) + beta_h(V));
}

/* Hitung nilai tunak dan konstanta waktu V = -100..50 mV (step 0.5 mV) ke CSV; 0 jika sukses. */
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
        /* Indeks bulat mencegah akumulasi galat pembulatan pada -55 dan -40 mV. */
        V = A_VMIN + A_DV * (double)k;
        ni = n_inf(V);
        mi = m_inf(V);
        hi = h_inf(V);
        tn = tau_n(V);
        tm = tau_m(V);
        th = tau_h(V);

        /* Pengecekan rentang gaya C89 sekaligus mendeteksi NaN/inf. */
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

/* Arus membran total keadaan tunak F(V) tanpa stimulus (Eq 17), uA/cm^2. */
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

/* Hampiran turunan F'(V) memakai beda terpusat langkah B_DV, uA/(cm^2*mV). */
double dF_rest(double V)
{
    /* Pakai dv (bukan h) agar tidak rancu dengan variabel gerbang h. */
    double dv;

    dv = B_DV;
    return (F_rest(V + dv) - F_rest(V - dv)) / (2.0 * dv);
}

/* Cari akar F_rest(V) = 0 dengan metode biseksi pada [a, b]; jumlah iterasi disimpan di *iter (-1 jika gagal). */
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
    /* Bentuk negasi perbandingan turut menangkap NaN pada standar C89. */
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

/* Cari akar F_rest(V) = 0 dengan Newton-Raphson dari x0; jumlah iterasi disimpan di *iter (-1 jika gagal). */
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

        /* Pengaman pembagian nol sekaligus menangkap NaN pada turunan. */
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

/* Jalankan Bagian B, simpan log iterasi ke CSV, dan kunci kondisi awal y0[0..3]; 0 jika sukses. */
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

    /* Gunakan hasil Newton-Raphson sebagai V0 karena residual umumnya lebih kecil. */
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
