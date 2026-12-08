#!/usr/bin/env python3
"""Compare the bands of WanTiBEXOS (wtb/out/bands_kpath_coord.dat, from the tb-SOC.dat of paoflow2wtb.py) with
the pw.x bands at the same k-points (qe/tmp_bands/mos2.save, run with bands.in written by this script).

    python compare_bands.py kpoints     # writes qe/bands.in with the k-points of the wtb.x path
    python compare_bands.py compare     # numbers and bands_compare.png

Both sets of bands are aligned at their valence band maximum (wtb.x writes E - VBM); nocc = number of
electrons of the pw.x run (spinor bands)."""
import sys
import xml.etree.ElementTree as ET

import numpy as np

HA = 27.211386245988


def read_wtb(path="wtb/out/bands_kpath_coord.dat"):
    blocks, cur = [], None
    for l in open(path):
        s = l.strip()
        if s.startswith("#band"):
            cur = []
            blocks.append(cur)
        elif s and not s.startswith("#"):
            cur.append([float(x) for x in s.split()[:5]])
    a = np.array(blocks)                               # (nbands, nk, 5): kx ky kz path energy
    return a[0, :, :3], a[0, :, 3], a[:, :, 4].T


def lattice():
    L = open("qe/scf.in").read().split("\n")
    i = [n for n, l in enumerate(L) if l.startswith("CELL_PARAMETERS")][0]
    return np.array([[float(x) for x in L[i + 1 + j].split()] for j in range(3)])


def kpoints():
    kc, _, _ = read_wtb()
    lat = lattice()
    # wtb.x writes Cartesian k in 1/A (with 2 pi): crystal coordinates k.a_i / 2 pi
    kf = kc @ lat.T / (2 * np.pi)
    for name, want in (("first", [0, 0, 0]), ("last", [0, 0, 0])):
        got = kf[0] if name == "first" else kf[-1]
        if np.abs(got - want).max() > 1e-4:
            sys.exit("unexpected {} k-point of the path: {}".format(name, got))
    s = open("qe/nscf.in").read()
    s = s.replace("calculation = 'nscf'", "calculation = 'bands'").replace("outdir = './tmp'", "outdir = './tmp_bands'")
    s = s[:s.index("K_POINTS")] + "K_POINTS crystal\n{}\n".format(len(kf)) + \
        "".join("  {:.10f} {:.10f} {:.10f} 1.0\n".format(*k) for k in kf)
    open("qe/bands.in", "w").write(s)
    print("qe/bands.in: {} k-points of the wtb.x path".format(len(kf)))


def compare(window=3.0):
    _, x, Ew = read_wtb()
    root = ET.parse("qe/tmp_bands/mos2.save/data-file-schema.xml").getroot()
    nocc = int(round(float(root.find(".//nelec").text)))
    Eq = np.array([[float(v) for v in ks.find("eigenvalues").text.split()] for ks in root.iter("ks_energies")]) * HA
    nb = min(Ew.shape[1], Eq.shape[1])
    Eq = Eq[:, :nb] - Eq[:, nocc - 1].max()
    Ew = Ew[:, :nb] - Ew[:, nocc - 1].max()
    near = np.abs(Eq) < window
    dv = np.abs(Ew[:, :nocc] - Eq[:, :nocc])[near[:, :nocc]].max()
    nc = nocc + 2
    dc = np.abs(Ew[:, nocc:nc] - Eq[:, nocc:nc]).max()
    kfr = read_wtb()[0] @ lattice().T / (2 * np.pi)
    iK = int(np.argmin(np.linalg.norm(kfr - [1 / 3, 1 / 3, 0], axis=1)))
    print("{} k-points; valence within {} eV of the VBM: max |E_wtb - E_pw| {:.4f} eV; lowest 2 conduction bands: "
          "{:.4f} eV".format(len(x), window, dv, dc))
    print("splitting of the top valence band at K: wtb.x {:.4f} eV, pw.x {:.4f} eV".format(
        Ew[iK, nocc - 1] - Ew[iK, nocc - 2], Eq[iK, nocc - 1] - Eq[iK, nocc - 2]))
    print("gap on the path: wtb.x {:.4f} eV, pw.x {:.4f} eV".format(
        Ew[:, nocc].min(), Eq[:, nocc].min()))
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig, ax = plt.subplots(figsize=(5, 6))
    for b in range(nb):
        ax.plot(x, Eq[:, b], color="0.6", lw=2.5, label="pw.x" if b == 0 else None)
        ax.plot(x, Ew[:, b], color="C3", lw=1, ls="--", label="wtb.x (paoflow2wtb)" if b == 0 else None)
    ticks = [x[0]] + [x[i] for i in range(1, len(x)) if abs(x[i] - x[i - 1]) < 1e-12] + [x[-1]]
    ax.set_xticks(ticks[:4])
    ax.set_xticklabels(["Γ", "M", "K", "Γ"][:len(ticks[:4])])
    for t in ticks:
        ax.axvline(t, color="k", lw=0.5)
    ax.set_xlim(x[0], x[-1])
    ax.set_ylim(-window, window)
    ax.set_ylabel("E − VBM (eV)")
    ax.set_title("MoS₂, PBE + SOC: QE + PAOFLOW → WanTiBEXOS")
    ax.legend(loc="lower right", fontsize=8)
    fig.tight_layout()
    fig.savefig("bands_compare.png", dpi=150)
    print("bands_compare.png")


if __name__ == "__main__":
    {"kpoints": kpoints, "compare": compare}[sys.argv[1]]()
