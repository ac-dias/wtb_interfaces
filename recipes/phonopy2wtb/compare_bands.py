#!/usr/bin/env python3
"""Overlay WanTiBEXOS bands.dat (omega^2) with the phonopy reference.

WanTiBEXOS writes E - VBM, where VBM is the maximum of band NOCPF over the path.
Use --nocpf with the value from the WanTiBEXOS input to undo that shift
(the shift is taken from the reference, max of band NOCPF).
"""
import argparse
import sys

import numpy as np


def read_bands(fn):
    bands, cur = [], []
    for line in open(fn):
        s = line.strip()
        if s.startswith("#"):
            if cur:
                bands.append(cur)
                cur = []
            continue
        if s:
            cur.append([float(x) for x in s.split()[:2]])
    if cur:
        bands.append(cur)
    return np.array(bands)


def main(argv=None):
    p = argparse.ArgumentParser(
        description="Compare WanTiBEXOS phonon bands (omega^2) with the phonopy reference.")
    p.add_argument("wtb", help="WanTiBEXOS bands.dat")
    p.add_argument("ref", help="reference from phonopy2wtb --band (bands_phonopy_ref.dat)")
    p.add_argument("--nocpf", type=int, default=3,
                   help="NOCPF used in the WanTiBEXOS input; 0 = no shift (default: %(default)s)")
    p.add_argument("--klabels", default=None, help="labels of the path nodes, e.g. 'G K M G'")
    p.add_argument("-o", "--output", default="bands_compare.png", help="figure (default: %(default)s)")
    p.add_argument("--units", default=None,
                   help="y-axis unit label (default: THz^2, or THz with --omega)")
    p.add_argument("--omega", action="store_true",
                   help="plot omega = sign(w2)*sqrt(|w2|) instead of omega^2 "
                        "(negative values = imaginary modes, phonopy convention)")
    args = p.parse_args(argv)

    w = read_bands(args.wtb)
    r = read_bands(args.ref)
    if w.shape != r.shape:
        sys.exit(f"error: shapes differ: wtb {w.shape} vs ref {r.shape}")
    shift = r[args.nocpf - 1, :, 1].max() if args.nocpf > 0 else 0.0
    w[:, :, 1] += shift
    err = np.abs(w[:, :, 1] - r[:, :, 1]).max()
    print(f"shift (max band {args.nocpf}) = {shift:.6f}")
    print(f"max |w2_wtb - w2_phonopy| = {err:.3e}   (max w2 = {r[:, :, 1].max():.4f})")

    if args.omega:
        for a in (w, r):
            a[:, :, 1] = np.sign(a[:, :, 1]) * np.sqrt(np.abs(a[:, :, 1]))
        err_w = np.abs(w[:, :, 1] - r[:, :, 1]).max()
        print(f"max |w_wtb - w_phonopy| = {err_w:.3e}   (max w = {r[:, :, 1].max():.4f})")
    units = args.units or ("THz" if args.omega else "THz$^2$")
    ylabel = rf"$\omega$ ({units})" if args.omega else rf"$\omega^2$ ({units})"

    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    fig, ax = plt.subplots(figsize=(5, 4))
    for ib in range(r.shape[0]):
        ax.plot(r[ib, :, 0], r[ib, :, 1], color="0.6", lw=3,
                label="phonopy" if ib == 0 else None)
        ax.plot(w[ib, :, 0], w[ib, :, 1], color="C0", lw=1, ls="--",
                label="WanTiBEXOS" if ib == 0 else None)
    if args.klabels:
        labels = args.klabels.split()
        x = r[0, :, 0]
        nseg = len(labels) - 1
        npts = len(x) // nseg
        ticks = [x[0]] + [x[(i + 1) * npts - 1] for i in range(nseg)]
        ax.set_xticks(ticks)
        ax.set_xticklabels([r"$\Gamma$" if l.upper() in ("G", "GAMMA") else l for l in labels])
        for t in ticks:
            ax.axvline(t, color="k", lw=0.5)
    ax.set_xlim(r[0, 0, 0], r[0, -1, 0])
    ax.set_ylabel(ylabel)
    ax.legend()
    fig.tight_layout()
    fig.savefig(args.output, dpi=200)
    print(f"figure: {args.output}")


if __name__ == "__main__":
    main()
