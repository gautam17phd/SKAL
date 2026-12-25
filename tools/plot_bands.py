#!/usr/bin/env python3
"""
plot_bands.py — plot a SKAL band structure (<prefix>_bands.dat).

    python plot_bands.py mos2_bands.dat                      # -> mos2_bands.png
    python plot_bands.py mos2_bands.dat --ewin -3 3 --out bands.pdf
    python plot_bands.py mos2_bands.dat --no-spin            # plain lines even with SOC

Energies are shown relative to the Fermi level in the file header (mid-gap for an insulator).
With SOC, bands are coloured by <sigma_z> (red +1, blue -1). Needs numpy and matplotlib.
"""
import argparse
import re
import numpy as np


def read(fn):
    head = [l for l in open(fn) if l.startswith("#")]
    txt = "".join(head)
    ef = float(re.search(r"E_F\(eV\)\s*=\s*(\S+)", txt).group(1))
    ns = int(re.search(r"nstates\s*=\s*(\d+)", txt).group(1))
    soc = re.search(r"soc\s*=\s*T", txt) is not None
    ticks = []
    for l in head:
        if l.startswith("# ticks:"):
            for t in l.split(":", 1)[1].split():
                lab, x = t.split("=")
                ticks.append((lab, float(x)))
    d = np.loadtxt(fn)
    x, E = d[:, 0], d[:, 1:1 + ns]
    S = d[:, 1 + ns:1 + 2 * ns] if soc else None
    return x, E - ef, S, ticks, ef


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("file")
    ap.add_argument("--ewin", type=float, nargs=2, default=[-3.0, 3.0], help="energy window (eV, relative to E_F)")
    ap.add_argument("--no-spin", action="store_true")
    ap.add_argument("--out", default=None)
    ap.add_argument("--title", default=None)
    a = ap.parse_args()
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.collections import LineCollection
    x, E, S, ticks, ef = read(a.file)
    ticks = [(lab, min(max(t, x[0]), x[-1])) for lab, t in ticks]   # header ticks are rounded to 1e-6
    fig, ax = plt.subplots(figsize=(5.2, 4.6), constrained_layout=True)
    spin = S is not None and not a.no_spin
    for b in range(E.shape[1]):
        if spin:
            seg = np.stack([np.column_stack([x[:-1], E[:-1, b]]), np.column_stack([x[1:], E[1:, b]])], axis=1)
            lc = LineCollection(seg, cmap="RdBu_r", norm=plt.Normalize(-1, 1), lw=1.6)
            lc.set_array(0.5 * (S[:-1, b] + S[1:, b]))
            ax.add_collection(lc)
        else:
            ax.plot(x, E[:, b], color="#1d5d86", lw=1.3)
    if spin:
        fig.colorbar(lc, ax=ax, pad=0.01, fraction=0.05).set_label(r"$\langle\sigma_z\rangle$")
    for lab, t in ticks[1:-1]:
        ax.axvline(t, color="#9aa7b3", lw=0.7)
    ax.axhline(0.0, color="#9aa7b3", lw=0.8, ls="--")
    ax.set_xticks([t for _, t in ticks])
    ax.set_xticklabels([r"$\Gamma$" if l.upper() in ("G", "GAMMA") else l for l, _ in ticks])
    ax.set_xlim(x[0], x[-1])
    ax.set_ylim(*a.ewin)
    ax.set_ylabel(r"$E - E_F$ (eV)")
    ax.set_title(a.title or f"SKAL bands{' (SOC)' if S is not None else ''}, E_F = {ef:.3f} eV", loc="left", fontsize=10)
    out = a.out or a.file.rsplit(".", 1)[0] + ".png"
    fig.savefig(out, dpi=200)
    print("saved", out)


if __name__ == "__main__":
    main()
