/* Simulasi numerik model Hodgkin-Huxley (C89) - Tahap 1: Bagian A. */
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

/* Menjalankan Bagian A dan mencetak verifikasi sekitar titik singularitas. */
int main(void)
{
    int i;
    int idx_cek[6] = { 89, 90, 91, 119, 120, 121 };
    double V;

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