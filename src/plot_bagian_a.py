"""Gambar grafik Bagian A: nilai tunak (kiri) dan konstanta waktu (kanan) dari data/bagian_a.csv.

Semua angka dihitung oleh program C; skrip ini hanya membaca CSV dan menggambarnya.
"""
import os
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

V_REST = -65.0
WARNA = {"n": "#2b6cb0", "m": "#c0392b", "h": "#2d6a4f"}


def cari_root_proyek():
    """Cari folder utama proyek, baik skrip dijalankan dari folder utama maupun dari src/."""
    script_dir = os.path.dirname(os.path.abspath(__file__))
    if os.path.basename(script_dir) == "src":
        return os.path.dirname(script_dir)
    if os.path.isdir(os.path.join(os.getcwd(), "data")):
        return os.getcwd()
    return script_dir


def atur_sumbu(ax, judul, label_y):
    """Atur judul, label, grid, dan garis penanda V istirahat untuk satu panel."""
    ax.axvline(V_REST, color="#888888", linestyle=":", linewidth=1.0,
               label=r"$V \approx -65$ mV (istirahat)")
    ax.set_title(judul)
    ax.set_xlabel(r"Tegangan membran $V$ (mV)")
    ax.set_ylabel(label_y)
    ax.set_xlim(-100.0, 50.0)
    ax.grid(True, linestyle="-", linewidth=0.5, alpha=0.4)
    ax.legend(loc="best", frameon=True, framealpha=0.92)


def main():
    """Baca CSV, cek isinya (301 baris tanpa NaN), simpan grafik, lalu cetak tau maksimum."""
    root_dir = cari_root_proyek()
    path_a = os.path.join(root_dir, "data", "bagian_a.csv")
    out_dir = os.path.join(root_dir, "plots")
    out_path = os.path.join(out_dir, "grafik_a1_a2_tunak_tau.png")

    df = pd.read_csv(path_a)
    if len(df) != 301:
        raise ValueError(f"bagian_a.csv berisi {len(df)} baris, seharusnya 301")
    if df.isna().any().any():
        raise ValueError("bagian_a.csv mengandung NaN")

    plt.rcParams.update({
        "font.size": 10,
        "axes.titlesize": 11,
        "axes.labelsize": 10,
        "legend.fontsize": 8.5,
        "xtick.labelsize": 9,
        "ytick.labelsize": 9,
    })

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11, 4.5), dpi=300)

    for x in ("n", "m", "h"):
        ax1.plot(df["V"], df[f"{x}_inf"], color=WARNA[x], linewidth=2.0,
                 label=rf"${x}_\infty(V)$")
        ax2.plot(df["V"], df[f"tau_{x}"], color=WARNA[x], linewidth=2.0,
                 label=rf"$\tau_{x}(V)$")

    ax1.set_ylim(-0.03, 1.03)
    atur_sumbu(ax1, r"(a) Nilai Tunak Gerbang (Eq 11, 13, 15)", r"Nilai tunak $x_\infty$")
    atur_sumbu(ax2, r"(b) Konstanta Waktu Gerbang (Eq 12, 14, 16)", r"Konstanta waktu $\tau_x$ (ms)")

    fig.tight_layout(pad=1.5)
    os.makedirs(out_dir, exist_ok=True)
    fig.savefig(out_path, dpi=300, bbox_inches="tight")
    plt.close(fig)

    print("Ringkasan Bagian A (dari CSV):")
    for x in ("n", "m", "h"):
        i = df[f"tau_{x}"].idxmax()
        print(f"tau_{x} maks = {df.loc[i, f'tau_{x}']:.4f} ms di V = {df.loc[i, 'V']:.1f} mV")
    print(f"Grafik tersimpan di {out_path}")


if __name__ == "__main__":
    main()
