"""Buat Grafik B1 (kurva F(V) dan konvergensi galat) dari CSV keluaran C."""
import os
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

GNA_BAR = 120.0
GK_BAR = 36.0
GL_BAR = 0.3
ENA = 50.0
EK = -77.0
EL = -54.4
TOL = 1e-6


def cari_root_proyek():
    """Temukan folder root proyek baik dijalankan dari root maupun dari src/."""
    script_dir = os.path.dirname(os.path.abspath(__file__))
    if os.path.basename(script_dir) == "src":
        return os.path.dirname(script_dir)
    if os.path.isdir(os.path.join(os.getcwd(), "data")):
        return os.getcwd()
    return script_dir


def main():
    root_dir = cari_root_proyek()
    path_a = os.path.join(root_dir, "data", "bagian_a.csv")
    path_b = os.path.join(root_dir, "data", "bagian_b_iterasi.csv")
    out_dir = os.path.join(root_dir, "plots")
    out_path = os.path.join(out_dir, "grafik_b1_f_rest.png")

    df_a = pd.read_csv(path_a)
    df_b = pd.read_csv(path_b)

    bis = df_b[df_b["metode"] == "bisection"].copy()
    newt = df_b[df_b["metode"] == "newton"].copy()

    if bis.empty or newt.empty:
        raise ValueError("Log iterasi bisection atau newton kosong di bagian_b_iterasi.csv")

    v_bis = float(bis.iloc[-1]["V_est"])
    f_bis = float(bis.iloc[-1]["F_val"])
    v_new = float(newt.iloc[-1]["V_est"])
    f_new = float(newt.iloc[-1]["F_val"])

    sub = df_a[(df_a["V"] >= -80.0 - 1e-9) & (df_a["V"] <= -50.0 + 1e-9)].copy()
    sub["F_V"] = (
        -GNA_BAR * (sub["m_inf"] ** 3) * sub["h_inf"] * (sub["V"] - ENA)
        - GK_BAR * (sub["n_inf"] ** 4) * (sub["V"] - EK)
        - GL_BAR * (sub["V"] - EL)
    )

    baris_m80 = sub[(sub["V"] - (-80.0)).abs() < 1e-6]
    baris_m70 = sub[(sub["V"] - (-70.0)).abs() < 1e-6]
    f_m80 = float(baris_m80["F_V"].iloc[0])
    f_x0 = float(baris_m70["F_V"].iloc[0])

    plt.rcParams.update({
        "font.size": 10,
        "axes.titlesize": 11,
        "axes.labelsize": 10,
        "legend.fontsize": 8.5,
        "xtick.labelsize": 9,
        "ytick.labelsize": 9,
    })

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11, 4.5), dpi=300)

    ax1.plot(sub["V"], sub["F_V"], color="#1f4e79", linewidth=2.0, label=r"$F(V)$ (Eq 17)")
    ax1.axhline(0.0, color="#444444", linestyle="--", linewidth=1.0, label=r"$F(V) = 0$")
    ax1.axvline(-80.0, color="#888888", linestyle=":", linewidth=1.0)
    ax1.axvline(-50.0, color="#888888", linestyle=":", linewidth=1.0,
                label="Batas biseksi [-80, -50] mV")
    ax1.scatter([-70.0], [f_x0], color="#d95f02", s=55, zorder=5,
                label=r"Tebakan awal Newton ($x_0 = -70$ mV)")
    ax1.scatter([v_new], [0.0], color="#c0392b", s=70, marker="D", zorder=6,
                label=rf"Akar $V_{{\mathrm{{rest}}}} = {v_new:.4f}$ mV")

    ax1.annotate(rf"$F(-80) = {f_m80:+.2f}$", xy=(-80.0, f_m80), xytext=(-78.5, 16.0),
                 fontsize=8, color="#333333",
                 arrowprops=dict(arrowstyle="->", color="#666666", lw=0.8))
    ax1.annotate(rf"$F(-70) = {f_x0:+.2f}$", xy=(-70.0, f_x0), xytext=(-75.5, -14.0),
                 fontsize=8, color="#d95f02",
                 arrowprops=dict(arrowstyle="->", color="#d95f02", lw=0.8))
    ax1.annotate(rf"$V_{{\mathrm{{rest}}}} \approx {v_new:.2f}$ mV", xy=(v_new, 0.0),
                 xytext=(-63.0, 12.0), fontsize=8, color="#c0392b",
                 arrowprops=dict(arrowstyle="->", color="#c0392b", lw=0.8))

    ax1.set_title(r"(a) Kurva $F(V)$ pada Selang $[-80, -50]$ mV")
    ax1.set_xlabel(r"Tegangan membran $V$ (mV)")
    ax1.set_ylabel(r"Arus tunak $F(V)$ ($\mu\mathrm{A/cm}^2$)")
    ax1.set_xlim(-81.5, -48.5)
    ax1.set_ylim(-66, 22)
    ax1.grid(True, linestyle="-", linewidth=0.5, alpha=0.4)
    ax1.legend(loc="lower left", frameon=True, framealpha=0.92)

    ax2.semilogy(bis["iterasi"], bis["err_est"], marker="o", markersize=4,
                 linewidth=1.7, color="#2b6cb0", label=f"Biseksi ({len(bis)} iterasi)")
    ax2.semilogy(newt["iterasi"], newt["err_est"], marker="s", markersize=5,
                 linewidth=1.9, color="#c0392b", label=f"Newton-Raphson ({len(newt)} iterasi)")
    ax2.axhline(TOL, color="#2d6a4f", linestyle="--", linewidth=1.1,
                label=r"Toleransi $10^{-6}$ mV")

    ax2.set_title("(b) Perbandingan Laju Konvergensi Estimasi Galat")
    ax2.set_xlabel("Nomor iterasi ($k$)")
    ax2.set_ylabel(r"Estimasi galat $\varepsilon_k$ (mV)")
    ax2.set_xlim(0.5, 26.0)
    ax2.set_xticks([1, 5, 10, 15, 20, 25])
    ax2.set_ylim(1e-12, 1e2)
    ax2.grid(True, which="both", linestyle="-", linewidth=0.5, alpha=0.35)
    ax2.legend(loc="upper right", frameon=True, framealpha=0.92)

    fig.tight_layout(pad=1.5)
    os.makedirs(out_dir, exist_ok=True)
    fig.savefig(out_path, dpi=300, bbox_inches="tight")
    plt.close(fig)

    print("Ringkasan Bagian B (dari CSV):")
    print(f"Biseksi        : {len(bis)} iterasi, V_rest = {v_bis:.10f} mV, F = {f_bis:.10e}")
    print(f"Newton-Raphson : {len(newt)} iterasi, V_rest = {v_new:.10f} mV, F = {f_new:.10e}")
    print(f"Selisih |V_bis - V_new| = {abs(v_bis - v_new):.10e} mV")
    print(f"Grafik tersimpan di {out_path}")


if __name__ == "__main__":
    main()
