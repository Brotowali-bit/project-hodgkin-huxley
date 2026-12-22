"""Gambar grafik Bagian C dari data/bagian_c_euler.csv dan data/bagian_c_rk4.csv.

C1 potensial membran V(t), C2 gerbang m, h, n, C3 konduktansi g_Na dan g_K,
C4 selisih V Euler terhadap RK4. Angkanya dari program C; skrip ini hanya menggambar.
"""
import os
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

WARNA_EU = "#d95f02"
WARNA_RK = "#1f4e79"
WARNA = {"n": "#2b6cb0", "m": "#c0392b", "h": "#2d6a4f"}


def cari_root_proyek():
    """Cari folder utama proyek, baik skrip dijalankan dari folder utama maupun dari src/."""
    script_dir = os.path.dirname(os.path.abspath(__file__))
    if os.path.basename(script_dir) == "src":
        return os.path.dirname(script_dir)
    if os.path.isdir(os.path.join(os.getcwd(), "data")):
        return os.getcwd()
    return script_dir


def tandai_stimulus(ax):
    """Arsir selang waktu pulsa arus, 5 <= t < 6 ms."""
    ax.axvspan(5.0, 6.0, color="#f2c94c", alpha=0.25, label=r"$I_{\mathrm{stim}} = 10\ \mu\mathrm{A/cm}^2$")


def rapikan(ax, judul, label_y):
    """Atur judul, label, sumbu waktu 0-30 ms, grid, dan legenda."""
    ax.set_title(judul)
    ax.set_xlabel(r"Waktu $t$ (ms)")
    ax.set_ylabel(label_y)
    ax.set_xlim(0.0, 30.0)
    ax.grid(True, linestyle="-", linewidth=0.5, alpha=0.4)
    ax.legend(loc="upper right", frameon=True, framealpha=0.92)


def simpan(fig, out_dir, nama):
    """Simpan gambar ke folder plots dengan resolusi 300 dpi."""
    path = os.path.join(out_dir, nama)
    fig.tight_layout(pad=1.5)
    fig.savefig(path, dpi=300, bbox_inches="tight")
    plt.close(fig)
    print(f"Grafik tersimpan di {path}")


def main():
    """Baca kedua CSV, cek isinya (3001 baris tanpa NaN), simpan empat grafik, lalu cetak ringkasan."""
    root_dir = cari_root_proyek()
    eu = pd.read_csv(os.path.join(root_dir, "data", "bagian_c_euler.csv"))
    rk = pd.read_csv(os.path.join(root_dir, "data", "bagian_c_rk4.csv"))
    out_dir = os.path.join(root_dir, "plots")
    os.makedirs(out_dir, exist_ok=True)

    for nama, df in (("euler", eu), ("rk4", rk)):
        if len(df) != 3001 or df.isna().any().any():
            raise ValueError(f"bagian_c_{nama}.csv harus 3001 baris tanpa NaN")

    plt.rcParams.update({
        "font.size": 10,
        "axes.titlesize": 11,
        "axes.labelsize": 10,
        "legend.fontsize": 8.5,
        "xtick.labelsize": 9,
        "ytick.labelsize": 9,
    })

    # C1: V(t) hasil Euler dan RK4, ditambah panel perbesaran di sekitar puncak.
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11, 4.5), dpi=300,
                                   gridspec_kw={"width_ratios": [2, 1]})
    tandai_stimulus(ax1)
    ax1.plot(eu["t"], eu["V"], color=WARNA_EU, linewidth=1.8, label="Euler")
    ax1.plot(rk["t"], rk["V"], color=WARNA_RK, linewidth=1.4, linestyle="--", label="RK4")
    rapikan(ax1, r"(a) Potensial Membran $V(t)$", r"$V$ (mV)")
    ax2.plot(eu["t"], eu["V"], color=WARNA_EU, linewidth=1.8, marker="o", markersize=2, label="Euler")
    ax2.plot(rk["t"], rk["V"], color=WARNA_RK, linewidth=1.4, linestyle="--", marker="s", markersize=2, label="RK4")
    ax2.set_xlim(7.2, 7.9)
    ax2.set_ylim(36.0, 40.0)
    ax2.set_title("(b) Perbesaran di Sekitar Puncak")
    ax2.set_xlabel(r"Waktu $t$ (ms)")
    ax2.set_ylabel(r"$V$ (mV)")
    ax2.grid(True, linestyle="-", linewidth=0.5, alpha=0.4)
    ax2.legend(loc="lower center", frameon=True, framealpha=0.92)
    simpan(fig, out_dir, "grafik_c1_V.png")

    # C2: gerbang m, h, n. RK4 garis penuh, Euler garis putus-putus.
    fig, ax = plt.subplots(figsize=(8, 4.5), dpi=300)
    tandai_stimulus(ax)
    for x in ("m", "h", "n"):
        ax.plot(rk["t"], rk[x], color=WARNA[x], linewidth=1.8, label=rf"${x}(t)$ RK4")
        ax.plot(eu["t"], eu[x], color=WARNA[x], linewidth=1.0, linestyle="--", alpha=0.8,
                label=rf"${x}(t)$ Euler")
    ax.set_ylim(-0.03, 1.03)
    rapikan(ax, r"Variabel Gerbang $m(t)$, $h(t)$, $n(t)$", "Fraksi gerbang terbuka")
    ax.legend(loc="upper right", ncol=2, frameon=True, framealpha=0.92)
    simpan(fig, out_dir, "grafik_c2_gerbang.png")

    # C3: konduktansi g_Na dan g_K dengan gaya garis yang sama.
    fig, ax = plt.subplots(figsize=(8, 4.5), dpi=300)
    tandai_stimulus(ax)
    ax.plot(rk["t"], rk["g_Na"], color="#c0392b", linewidth=1.8, label=r"$g_{Na}(t)$ RK4")
    ax.plot(eu["t"], eu["g_Na"], color="#c0392b", linewidth=1.0, linestyle="--", label=r"$g_{Na}(t)$ Euler")
    ax.plot(rk["t"], rk["g_K"], color="#2b6cb0", linewidth=1.8, label=r"$g_K(t)$ RK4")
    ax.plot(eu["t"], eu["g_K"], color="#2b6cb0", linewidth=1.0, linestyle="--", label=r"$g_K(t)$ Euler")
    rapikan(ax, r"Konduktansi $g_{Na}(t)$ dan $g_K(t)$", r"Konduktansi (mS/cm$^2$)")
    simpan(fig, out_dir, "grafik_c3_konduktansi.png")

    # C4: selisih V Euler dikurangi V RK4 di setiap titik waktu.
    selisih = eu["V"] - rk["V"]
    fig, ax = plt.subplots(figsize=(8, 4.0), dpi=300)
    tandai_stimulus(ax)
    ax.plot(eu["t"], selisih, color="#6a3d9a", linewidth=1.5, label=r"$V_{\mathrm{Euler}} - V_{\mathrm{RK4}}$")
    ax.axhline(0.0, color="#444444", linewidth=0.8)
    rapikan(ax, "Selisih Potensial Membran Euler terhadap RK4", "Selisih (mV)")
    simpan(fig, out_dir, "grafik_c4_selisih.png")

    i_eu = eu["V"].idxmax()
    i_rk = rk["V"].idxmax()
    i_sel = selisih.abs().idxmax()
    print("Ringkasan Bagian C (dari CSV):")
    print(f"Euler : V puncak = {eu.loc[i_eu, 'V']:.4f} mV pada t = {eu.loc[i_eu, 't']:.2f} ms")
    print(f"RK4   : V puncak = {rk.loc[i_rk, 'V']:.4f} mV pada t = {rk.loc[i_rk, 't']:.2f} ms")
    print(f"Selisih |V| terbesar = {abs(selisih[i_sel]):.4f} mV pada t = {eu.loc[i_sel, 't']:.2f} ms")
    print(f"g_Na maks RK4 = {rk['g_Na'].max():.4f} mS/cm^2, g_K maks RK4 = {rk['g_K'].max():.4f} mS/cm^2")


if __name__ == "__main__":
    main()
