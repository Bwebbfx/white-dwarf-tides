"""Figures: model_overview.png (model A) and n2_comparison.png (N2a vs N2_thermo)."""
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

C = dict(blue="#257de0", orange="#f47230", aqua="#00b894", yellow="#f2a600", gray="#666666", text="#191919")
SPC = [("XH", "H", C["blue"]), ("XHe", "He", C["orange"]), ("XC", "C", C["aqua"]), ("XO", "O", C["yellow"])]
plt.rcParams.update({"font.size": 9, "axes.edgecolor": "#999999", "axes.labelcolor": C["text"],
                     "xtick.color": "#555555", "ytick.color": "#555555", "axes.grid": True,
                     "grid.color": "#e6e6e6", "grid.linewidth": 0.6, "lines.linewidth": 1.6})

def load(name):
    d = np.load(name + ".npz")
    return {k: d[k] for k in d.files}

def overview(name="co06_hot", out="model_overview.png"):
    d = load(name)
    R, M, wd2 = float(d["R"]), float(d["M"]), float(d["omega_dyn"]) ** 2
    x = d["r"] / R
    lq = np.log10(np.clip(d["q"], 1e-300, 1))
    fig, ax = plt.subplots(4, 2, figsize=(10, 11), sharex="col")
    for j, (xx, lab) in enumerate(((x, "r / R"), (lq, r"log$_{10}$ q,  q = 1 - m/M"))):
        ax[0, j].plot(xx, np.log10(d["rho"]), color=C["blue"])
        ax[0, j].set_ylabel(r"log$_{10}\,\rho$ [g cm$^{-3}$]")
        ax[1, j].plot(xx, np.log10(d["T"]), color=C["orange"])
        ax[1, j].set_ylabel(r"log$_{10}$ T [K]")
        for k, s, col in SPC:
            ax[2, j].plot(xx, d[k], color=col, label=s, ls="--" if s == "C" else "-",
                          lw=2.4 if s == "O" else 1.6, zorder=3 if s == "C" else 2)
        ax[2, j].set_ylabel("mass fraction")
        ax[2, j].set_ylim(-0.03, 1.03)
        ax[3, j].semilogy(xx[1:], d["N2"][1:] / wd2, color=C["blue"])
        ax[3, j].set_ylabel(r"$N^2/(GM/R^3)$")
        ax[3, j].set_ylim(1e-6, 1e4)
        ax[3, j].set_xlabel(lab)
        for xt in (np.log10(d["MHe_frac"]) if d["MHe_frac"] > 0 else None, np.log10(d["MH_frac"])):
            if xt is None:
                continue
            xv = xt if j == 1 else np.interp(-xt, -lq, x)
            for a in ax[:, j]:
                a.axvline(xv, color=C["gray"], lw=0.7, ls=":")
    ax[2, 0].legend(loc="center left", frameon=False)
    ax[2, 0].text(0.30, 0.56, "C = O = 0.5 in the core (C dashed)", fontsize=8, color=C["gray"])
    ax[0, 1].set_xlim(0.5, -16)
    for a in ax[:, 1]:
        a.set_xlim(0.2, np.log10(d["q"][-2]) - 0.3)
    # inset: zoom on outer layers in r/R
    fig.suptitle("Model %s: M=%.2f Msun, Tc=%.1e K, R=%.4e cm (%.5f Rsun), dotted: C/He, He/H centres" %
                 (name, M / 1.98841e33, float(d["Tc"]), R, R / 6.957e10), fontsize=10)
    fig.tight_layout(rect=(0, 0, 1, 0.97))
    fig.savefig(out, dpi=130)
    plt.close(fig)

def n2cmp(names=("co06_hot", "co06_warm", "co06_cool", "he03"), out="n2_comparison.png"):
    fig, ax = plt.subplots(3, 1, figsize=(8, 10))
    d = load(names[0])
    R, wd2 = float(d["R"]), float(d["omega_dyn"]) ** 2
    x = d["r"] / R
    ax[0].semilogy(x[1:], d["N2a_raw"][1:] / wd2, color=C["blue"], label=r"$N^2_a=-g(d\ln\rho/dr+g/c_s^2)$ (spline of $\ln\rho$)")
    ax[0].semilogy(x[1:], d["N2_thermo"][1:] / wd2, color=C["orange"], ls="--", label=r"$N^2_{\rm thermo}$ (Ledoux, EOS derivatives)")
    ax[0].set_ylabel(r"$N^2/(GM/R^3)$"); ax[0].set_xlabel("r / R"); ax[0].set_ylim(1e-6, 1e4)
    ax[0].legend(frameon=False, loc="upper left"); ax[0].set_title("Model %s" % names[0], fontsize=10)
    cols = [C["blue"], C["orange"], C["aqua"], C["yellow"]]
    for nm, col in zip(names, cols):
        d = load(nm)
        x = d["r"] / float(d["R"])
        rel = np.abs(d["N2a_raw"] / d["N2_thermo"] - 1)
        ax[1].semilogy(x[1:], rel[1:], color=col, lw=0.8, label=nm)
        lq = np.log10(np.clip(d["q"], 1e-300, 1))
        ax[2].semilogy(lq[1:], rel[1:], color=col, lw=0.8, label=nm)
    for a in ax[1:]:
        a.axhline(1e-4, color=C["gray"], ls=":", lw=0.8)
        a.set_ylabel(r"$|N^2_a/N^2_{\rm thermo}-1|$ (pointwise)")
        a.set_ylim(1e-12, 1)
        a.legend(frameon=False, ncol=4, loc="upper center")
    ax[1].axvline(0.02, color=C["gray"], ls="--", lw=0.8)
    ax[1].text(0.025, 1e-2, "r < 0.02R: saved N2 uses N2_thermo", fontsize=8, color=C["gray"])
    ax[1].set_xlabel("r / R"); ax[2].set_xlabel(r"log$_{10}$ q"); ax[2].set_xlim(0.2, -17)
    fig.tight_layout()
    fig.savefig(out, dpi=130)
    plt.close(fig)

def allmodels(out="models_N2_all.png"):
    fig, ax = plt.subplots(1, 2, figsize=(11, 4.2))
    for nm, col in zip(("co06_hot", "co06_warm", "co06_cool", "he03"), [C["blue"], C["orange"], C["aqua"], C["yellow"]]):
        d = load(nm)
        wd2 = float(d["omega_dyn"]) ** 2
        lq = np.log10(np.clip(d["q"], 1e-300, 1))
        ax[0].semilogy(d["r"][1:] / float(d["R"]), d["N2"][1:] / wd2, color=col, label=nm)
        ax[1].semilogy(lq[1:], d["N2"][1:] / wd2, color=col, label=nm)
    ax[0].set_xlabel("r / R"); ax[1].set_xlabel(r"log$_{10}$ q"); ax[1].set_xlim(0.2, -17)
    for a in ax:
        a.set_ylabel(r"$N^2/(GM/R^3)$"); a.set_ylim(1e-6, 1e4); a.legend(frameon=False)
    fig.tight_layout(); fig.savefig(out, dpi=130); plt.close(fig)

if __name__ == "__main__":
    overview(); n2cmp(); allmodels()
