"""Trajectory viewer (MD and optimisation), in the spirit of ASE's GUI: play the frames in the 3D view, with
the energy, temperature and conserved-energy curves underneath; the gold cursor follows the frame, and
clicking a curve jumps to that frame. Analysis: radial distribution function and mean-squared displacement
(self-diffusion coefficient)."""
import os

import numpy as np

from .app_qt import QtCore, QtWidgets
from . import formats as F
from . import theme
from .theme import FlowLayout, scrolled

Qt = QtCore.Qt
HARTREE_EV = 27.211386245988


class TrajectoryPanel(QtWidgets.QWidget):
    def __init__(self, main, SplatPanel, Canvas, plot_box):
        super().__init__()
        self.main = main
        self.frames, self.kind, self.md, self.source = [], "", None, ""
        self.i = 0
        self._Canvas = Canvas; self._plot_box = plot_box
        lay = QtWidgets.QVBoxLayout(self)
        top = QtWidgets.QHBoxLayout()
        self.view = SplatPanel(self)
        top.addWidget(self.view, 3)
        side = QtWidgets.QVBoxLayout()
        def head(t):
            l = QtWidgets.QLabel(t); l.setObjectName("acc"); return l
        side.addWidget(head("frame"))
        self.l_frame = QtWidgets.QLabel("no trajectory loaded — run md or opt, or open an .xyz")
        self.l_frame.setWordWrap(True); self.l_frame.setTextInteractionFlags(Qt.TextInteractionFlag.TextSelectableByMouse)
        side.addWidget(self.l_frame)
        side.addWidget(head("display"))
        self.c_wrap = QtWidgets.QCheckBox("wrap atoms into the cell")
        self.c_center = QtWidgets.QCheckBox("keep the view fixed"); self.c_center.setChecked(True)
        side.addWidget(self.c_wrap); side.addWidget(self.c_center)
        side.addWidget(head("analysis"))
        self.b_rdf = QtWidgets.QPushButton("radial distribution g(r)…")
        self.b_msd = QtWidgets.QPushButton("mean-squared displacement / D…")
        self.b_bond = QtWidgets.QPushButton("distance between two atoms…")
        self.b_use = QtWidgets.QPushButton("use this frame in the Structure tab")
        self.b_save = QtWidgets.QPushButton("save this frame…")
        self.b_open = QtWidgets.QPushButton("open trajectory (.xyz)…")
        for b in (self.b_rdf, self.b_msd, self.b_bond, self.b_use, self.b_save, self.b_open):
            side.addWidget(b)
        side.addStretch(1)
        sw = QtWidgets.QWidget(); sw.setLayout(side)
        ss = scrolled(sw); ss.setMinimumWidth(220); ss.setMaximumWidth(330)
        top.addWidget(ss, 1)
        # top (3D view) and bottom (curves) share a splitter: drag the handle to resize, or hide the curves
        self.split = QtWidgets.QSplitter(Qt.Orientation.Vertical)
        self.split.setChildrenCollapsible(True)
        tw = QtWidgets.QWidget(); self._tv = QtWidgets.QVBoxLayout(tw); self._tv.setContentsMargins(0, 0, 0, 0)
        self._tv.addLayout(top, 1)
        self.split.addWidget(tw)
        lay.addWidget(self.split, 1)
        # playback
        pb = FlowLayout()
        self.b_first = QtWidgets.QPushButton("|◀"); self.b_prev = QtWidgets.QPushButton("◀")
        self.b_play = QtWidgets.QPushButton("▶ play"); self.b_play.setCheckable(True); self.b_play.setObjectName("tool")
        self.b_next = QtWidgets.QPushButton("▶"); self.b_last = QtWidgets.QPushButton("▶|")
        self.slider = QtWidgets.QSlider(Qt.Orientation.Horizontal); self.slider.setRange(0, 0)
        self.l_pos = QtWidgets.QLabel("0 / 0")
        self.fps = QtWidgets.QSpinBox(); self.fps.setRange(1, 60); self.fps.setValue(15); self.fps.setSuffix(" fps")
        self.stride = QtWidgets.QSpinBox(); self.stride.setRange(1, 1000); self.stride.setValue(1)
        self.stride.setPrefix("stride ")
        self.c_loop = QtWidgets.QCheckBox("loop"); self.c_loop.setChecked(True)
        for w in (self.b_first, self.b_prev, self.b_play, self.b_next, self.b_last):
            pb.addWidget(w)
        pb.addWidget(self.fps); pb.addWidget(self.stride); pb.addWidget(self.c_loop)
        sl = QtWidgets.QHBoxLayout(); sl.addWidget(self.slider, 1); sl.addWidget(self.l_pos)
        self.b_plots = QtWidgets.QPushButton("hide plots")
        self.b_plots.setToolTip("show or hide the energy / temperature curves (or drag the bar above them)")
        pb.addWidget(self.b_plots)
        pb.addWidget(self.view.b_display); pb.addWidget(self.view.b_viewmenu)
        self._tv.addLayout(sl); self._tv.addLayout(pb)             # playback stays under the 3D view
        # curves (journal page)
        self.canvas = Canvas(self, 8, 3.2)
        self.plots = plot_box(self, self.canvas)
        self.split.addWidget(self.plots)
        self.split.setStretchFactor(0, 3); self.split.setStretchFactor(1, 1)
        self.split.setSizes([600, 220])
        self.split.setHandleWidth(7)
        self.split.splitterMoved.connect(lambda *_: self._sync_plot_button())
        self.b_plots.clicked.connect(self.toggle_plots)
        self.timer = QtCore.QTimer(self); self.timer.timeout.connect(self._tick)
        self.cursors = []
        # signals
        self.slider.valueChanged.connect(self.show_frame)
        self.b_first.clicked.connect(lambda: self.slider.setValue(0))
        self.b_last.clicked.connect(lambda: self.slider.setValue(self.slider.maximum()))
        self.b_prev.clicked.connect(lambda: self.slider.setValue(max(0, self.i - self.stride.value())))
        self.b_next.clicked.connect(lambda: self.slider.setValue(min(self.slider.maximum(), self.i + self.stride.value())))
        self.b_play.toggled.connect(self._play)
        self.fps.valueChanged.connect(lambda v: self.timer.setInterval(int(1000 / v)))
        self.c_wrap.toggled.connect(lambda _: self.show_frame(self.i))
        self.canvas.mpl_connect("button_press_event", self._clicked)
        self.canvas.mpl_connect("motion_notify_event", lambda e: e.button == 1 and self._clicked(e))
        self.b_rdf.clicked.connect(self.rdf)
        self.b_msd.clicked.connect(self.msd)
        self.b_bond.clicked.connect(self.bond_vs_time)
        self.b_use.clicked.connect(self.use_frame)
        self.b_save.clicked.connect(self.save_frame)
        self.b_open.clicked.connect(self.open_file)
        self.draw_curves()

    # ------------------------------------------------------------------ layout
    def toggle_plots(self):
        sizes = self.split.sizes()
        if len(sizes) == 2 and sizes[1] > 0:           # hide: remember the height
            self._plot_h = sizes[1]
            self.split.setSizes([sizes[0] + sizes[1], 0])
        else:
            h = getattr(self, "_plot_h", 220) or 220
            tot = sum(sizes) or 820
            self.split.setSizes([max(tot - h, 100), h])
        self._sync_plot_button()

    def _sync_plot_button(self):
        sizes = self.split.sizes()
        hidden = len(sizes) == 2 and sizes[1] == 0
        self.b_plots.setText("[ show plots ]" if hidden else "[ hide plots ]")

    # ------------------------------------------------------------------ data
    def load(self, path, md=None):
        try:
            frames = F.read_xyz_frames(path)
        except Exception as exc:                       # noqa: BLE001
            self.l_frame.setText(f"could not read {os.path.basename(path)}: {exc}")
            return False
        if not frames:
            return False
        self.frames, self.source, self.md = frames, path, md
        self.kind = "md" if "time_fs" in frames[0]["info"] else ("opt" if "E(Ha)" in frames[0]["info"] else "xyz")
        self.slider.blockSignals(True); self.slider.setRange(0, len(frames) - 1); self.slider.setValue(0)
        self.slider.blockSignals(False)
        self.i = 0
        st = self._structure(0)
        self.view.set_structure(st)
        self.draw_curves(); self.show_frame(0)
        return True

    def open_file(self):
        fn, _ = QtWidgets.QFileDialog.getOpenFileName(self, "Trajectory", self.main.start_dir(), "xyz (*.xyz);;All (*)")
        if fn:
            md = None
            dat = fn[:-4] + ".dat"                     # <prefix>_md.xyz -> <prefix>_md.dat
            if os.path.exists(dat):
                try:
                    md = F.parse_md(open(dat).read())
                except Exception:                      # noqa: BLE001
                    md = None
            self.load(fn, md)

    def _structure(self, i):
        fr = self.frames[i]
        lat = fr["lattice"]
        xyz = fr["xyz"]
        if self.c_wrap.isChecked() and lat is not None:
            frac = xyz @ np.linalg.inv(lat); frac -= np.floor(frac); xyz = frac @ lat
        return F.Structure(fr["symbols"], xyz, lat)

    def times(self):
        """x values of the frames: time (fs) for MD, step for optimisations"""
        if self.kind == "md":
            return np.array([f["info"].get("time_fs", k) for k, f in enumerate(self.frames)])
        return np.arange(len(self.frames), dtype=float)

    # ------------------------------------------------------------------ playback
    def _play(self, on):
        self.b_play.setText("❚❚ pause" if on else "▶ play")
        if on:
            self.timer.start(int(1000 / self.fps.value()))
        else:
            self.timer.stop()

    def _tick(self):
        if not self.frames:
            self.b_play.setChecked(False); return
        j = self.i + self.stride.value()
        if j > self.slider.maximum():
            if not self.c_loop.isChecked():
                self.b_play.setChecked(False); return
            j = 0
        self.slider.setValue(j)

    def show_frame(self, i):
        if not self.frames:
            return
        self.i = int(i)
        st = self._structure(self.i)
        self.view.structure = st
        self.view.rebuild(reset=not self.c_center.isChecked())
        fr = self.frames[self.i]; inf = fr["info"]
        n = len(self.frames)
        self.l_pos.setText(f"{self.i + 1} / {n}")
        lines = [f"{os.path.basename(self.source)}", f"frame {self.i + 1} of {n} · {len(fr['symbols'])} atoms"]
        if self.kind == "md":
            lines.append(f"time       {inf.get('time_fs', 0):.2f} fs")
            if "energy_Ha" in inf:
                lines.append(f"E_pot      {inf['energy_Ha']:.8f} Ha")
            if "T_K" in inf:
                lines.append(f"T          {inf['T_K']:.1f} K")
        elif self.kind == "opt":
            lines.append(f"E          {inf.get('E(Ha)', float('nan')):.8f} Ha")
            lines.append(f"max |F|    {inf.get('max|F|(Ha/bohr)', float('nan')):.2e} Ha/bohr")
        self.l_frame.setText("\n".join(lines))
        x = self.times()[self.i]
        for c in self.cursors:
            c.set_xdata([x, x])
        self.canvas.draw_idle()

    def _clicked(self, e):
        if e.inaxes is None or not self.frames or e.xdata is None:
            return
        t = self.times()
        self.slider.setValue(int(np.argmin(np.abs(t - e.xdata))))

    # ------------------------------------------------------------------ curves
    def draw_curves(self):
        fig = self.canvas.fig; fig.clear(); self.cursors = []
        if not self.frames:
            ax = fig.add_subplot(111); ax.axis("off")
            ax.text(0.5, 0.5, "no trajectory", ha="center", va="center", color="#777")
            self.canvas.draw_idle(); return
        series = []
        if self.kind == "md":
            d = self.md
            if d is not None and len(d["t"]):
                t = d["t"]
                series = [(t, (d["epot"] - d["epot"].mean()) * HARTREE_EV,
                           r"$E_\mathrm{pot}-\langle E_\mathrm{pot}\rangle$ (eV)", "#1d5d86"),
                          (t, d["T"], r"$T$ (K)", "#c0432c"),
                          (t, (d["econs"] - d["econs"][0]) * HARTREE_EV * 1000 / max(d["nat"], 1),
                           r"$\Delta E_\mathrm{cons}$ (meV/atom)", "#2e7d4f")]
            else:
                t = self.times()
                E = np.array([f["info"].get("energy_Ha", np.nan) for f in self.frames])
                T = np.array([f["info"].get("T_K", np.nan) for f in self.frames])
                series = [(t, (E - np.nanmean(E)) * HARTREE_EV, r"$E_\mathrm{pot}-\langle E_\mathrm{pot}\rangle$ (eV)",
                           "#1d5d86"), (t, T, r"$T$ (K)", "#c0432c")]
            xl = "time (fs)"
        elif self.kind == "opt":
            t = self.times()
            E = np.array([f["info"].get("E(Ha)", np.nan) for f in self.frames])
            G = np.array([f["info"].get("max|F|(Ha/bohr)", np.nan) for f in self.frames])
            series = [(t, (E - E[-1]) * HARTREE_EV, r"$E-E_\mathrm{final}$ (eV)", "#1d5d86"),
                      (t, G, r"max $|F|$ (Ha/bohr)", "#c0432c")]
            xl = "step"
        else:
            ax = fig.add_subplot(111); ax.axis("off")
            ax.text(0.5, 0.5, "no energies in this file", ha="center", va="center", color="#777")
            self.canvas.draw_idle(); return
        axes = fig.subplots(len(series), 1, sharex=True) if len(series) > 1 else [fig.add_subplot(111)]
        x0 = self.times()[self.i]
        for ax, (t, y, lab, col) in zip(axes, series):
            ax.plot(t, y, color=col, lw=0.9)
            if "max" in lab:
                ax.set_yscale("log")
            ax.set_ylabel(lab, fontsize=9)
            self.cursors.append(ax.axvline(x0, color="#b8862b", lw=1.4))
        axes[-1].set_xlabel(xl + "   —  click or drag to jump to a frame")
        self.canvas.draw_idle()

    # ------------------------------------------------------------------ analysis
    def _plot_dialog(self, title):
        d = QtWidgets.QDialog(self); d.setWindowTitle(title); d.resize(760, 520)
        v = QtWidgets.QVBoxLayout(d)
        c = self._Canvas(d, 7, 4.5)
        v.addWidget(self._plot_box(d, c), 1)
        return d, c, v

    def _pairs(self):
        sp = sorted(set(self.frames[0]["symbols"]))
        return [f"{a}–{b}" for i, a in enumerate(sp) for b in sp[i:]]

    def rdf(self):
        if not self.frames:
            return
        pair, ok = QtWidgets.QInputDialog.getItem(self, "g(r)", "pair", ["all"] + self._pairs(), 0, False)
        if not ok:
            return
        rmax, dr = 8.0, 0.05
        lat = self.frames[0]["lattice"]
        if lat is not None:
            # largest sphere inside the cell (minimum image is then exact)
            vol = abs(np.linalg.det(lat))
            h = [vol / np.linalg.norm(np.cross(lat[(k + 1) % 3], lat[(k + 2) % 3])) for k in range(3)]
            rmax = min(rmax, 0.5 * min(h))
        bins = np.arange(0, rmax + dr, dr); hist = np.zeros(len(bins) - 1)
        sym = np.array(self.frames[0]["symbols"])
        if pair == "all":
            A = B = np.ones(len(sym), bool)
        else:
            a, b = pair.split("–"); A, B = sym == a, sym == b
        nfr = 0
        step = max(1, len(self.frames) // 300)
        for fr in self.frames[::step]:
            X = fr["xyz"]
            D = X[B][None, :, :] - X[A][:, None, :]
            if lat is not None:
                inv = np.linalg.inv(lat)
                f = D @ inv; f -= np.round(f); D = f @ lat
            r = np.linalg.norm(D, axis=2)
            r = r[r > 1e-6]
            hist += np.histogram(r, bins)[0]; nfr += 1
        rc = 0.5 * (bins[1:] + bins[:-1]); shell = 4 * np.pi * rc ** 2 * dr
        na, nb = A.sum(), B.sum()
        if lat is not None:
            rho = nb / abs(np.linalg.det(lat))
            g = hist / (nfr * na * rho * shell)
            ylab = r"$g(r)$"
        else:
            g = hist / (nfr * shell); ylab = r"pair density (Å$^{-3}$, cluster: unnormalised)"
        d, c, _ = self._plot_dialog(f"g(r) {pair}")
        ax = c.fig.add_subplot(111); ax.plot(rc, g, color="#1d5d86")
        ax.set_xlabel(r"$r$ (Å)"); ax.set_ylabel(ylab); ax.set_title(f"{pair}, {nfr} frames", loc="left", fontsize=10)
        k = np.argmax(g); ax.annotate(f"first peak {rc[k]:.3f} Å", (rc[k], g[k]), xytext=(10, -14),
                                      textcoords="offset points", fontsize=9)
        c.draw_idle(); d.show()

    def msd(self):
        if not self.frames or self.kind != "md":
            QtWidgets.QMessageBox.information(self, "MSD", "Needs an MD trajectory (SKAL writes unwrapped positions).")
            return
        t = self.times() / 1000.0                      # ps
        X = np.array([f["xyz"] for f in self.frames])  # unwrapped
        sym = np.array(self.frames[0]["symbols"])
        com = X.mean(1, keepdims=True)                 # remove centre-of-mass drift
        X = X - com
        d, c, v = self._plot_dialog("mean-squared displacement")
        ax = c.fig.add_subplot(111)
        txt = []
        cols = ["#1d5d86", "#c0432c", "#2e7d4f", "#7b4fa0", "#b8862b"]
        for k, s in enumerate(sorted(set(sym))):
            m = sym == s
            msd = ((X[:, m] - X[0, m]) ** 2).sum(2).mean(1)
            ax.plot(t, msd, color=cols[k % len(cols)], label=s)
            h = len(t) // 2
            if len(t) - h >= 3 and np.ptp(t[h:]) > 0:
                slope = np.polyfit(t[h:], msd[h:], 1)[0]            # Å²/ps
                D = slope / 6 * 1e-4                                 # cm²/s
                txt.append(f"{s}: D ≈ {D:.2e} cm²/s")
        ax.set_xlabel(r"$t$ (ps)"); ax.set_ylabel(r"MSD (Å$^2$)"); ax.legend()
        ax.set_title("; ".join(txt) + "   (fit to the second half; single time origin)", loc="left", fontsize=9)
        c.draw_idle(); d.show()

    def bond_vs_time(self):
        if not self.frames:
            return
        txt, ok = QtWidgets.QInputDialog.getText(self, "distance vs time", "atom numbers (1-based)", text="1 2")
        if not ok:
            return
        try:
            i, j = [int(x) - 1 for x in txt.replace(",", " ").split()[:2]]
        except ValueError:
            return
        lat = self.frames[0]["lattice"]
        r = []
        for fr in self.frames:
            dv = fr["xyz"][j] - fr["xyz"][i]
            if lat is not None:
                f = dv @ np.linalg.inv(lat); f -= np.round(f); dv = f @ lat
            r.append(np.linalg.norm(dv))
        sym = self.frames[0]["symbols"]
        d, c, _ = self._plot_dialog("distance")
        ax = c.fig.add_subplot(111)
        ax.plot(self.times(), r, color="#1d5d86")
        ax.set_xlabel("time (fs)" if self.kind == "md" else "step")
        ax.set_ylabel(f"$r$({sym[i]}{i + 1}–{sym[j]}{j + 1}) (Å)")
        ax.set_title(f"mean {np.mean(r):.4f} Å, std {np.std(r):.4f} Å", loc="left", fontsize=10)
        c.draw_idle(); d.show()

    def use_frame(self):
        if self.frames:
            self.main.structure_tab.set_structure(self._structure(self.i), None,
                                                  f"{os.path.basename(self.source)} frame {self.i + 1}")
            self.main.tabs.setCurrentWidget(self.main.structure_tab)

    def save_frame(self):
        if not self.frames:
            return
        fn, _ = QtWidgets.QFileDialog.getSaveFileName(self, "Save frame", self.main.start_dir(),
                                                      "DFTB+ gen (*.gen);;xyz (*.xyz)")
        if fn:
            st = self._structure(self.i)
            (F.write_xyz if fn.lower().endswith(".xyz") else F.write_gen)(fn, st)
