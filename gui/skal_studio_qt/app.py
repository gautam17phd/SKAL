"""SKAL Studio — desktop interface for SKAL (Slater–Koster Atomistic Library).

Project folder -> jobs (one subfolder each: skal.in, geometry, outputs, skal.log, studio.json).
Tabs: Structure (view / build), Input (namelist), Run (local, serial or MPI, live log), Results.
"""
import json
import os
import sys

import numpy as np

from .app_qt import QtCore, QtGui, QtWidgets, Signal, QT_API

import matplotlib
import matplotlib.colors
matplotlib.use("QtAgg")
from matplotlib.figure import Figure
from matplotlib.backends.backend_qtagg import FigureCanvasQTAgg, NavigationToolbar2QT
from matplotlib.collections import LineCollection

from . import formats as F
from . import theme
from .builder import BuildPanel
from .trajectory import TrajectoryPanel
matplotlib.rcParams.update(theme.journal_rc())
__version__ = "0.5.6"
from . import builders as B
from .splat_view import SplatPanel, set_default_gl_format

Qt = QtCore.Qt
HARTREE_EV = F.HARTREE_EV
ELEMENT_COLOURS = {"Mo": "#7b5ea7", "W": "#4b6f8f", "Cr": "#8a8f5c", "S": "#e2b53e", "Se": "#d9822b",
                   "Te": "#9c6644", "C": "#4a4a4a", "H": "#d0d0d0", "N": "#4466cc", "O": "#d64541",
                   "B": "#e88d8d", "Si": "#b8a37a"}
ELEMENT_SIZE = {"Mo": 70, "W": 75, "Cr": 60, "S": 40, "Se": 48, "Te": 55}
DEFAULT_SPECIES = {  # element: (lmax, xi s p d f in mHa)
    "Mo": ("d", [0, 0, 3.39, 0]), "W": ("d", [0, 0, 11.33, 0]), "S": ("p", [0, 2.92, 0, 0]),
    "Se": ("p", [0, 12.63, 0, 0]), "Te": ("p", [0, 0, 0, 0]), "C": ("p", [0, 0, 0, 0]), "H": ("s", [0, 0, 0, 0]),
}
PATHS = {
    "Γ–M–K–Γ, K = (−1/3, 1/3)": [("G", 0, 0, 0), ("M", -0.5, 0, 0), ("K", -1 / 3, 1 / 3, 0), ("G", 0, 0, 0)],
    "Γ–M–K–Γ, K = (1/3, −1/3)": [("G", 0, 0, 0), ("M", 0.5, 0, 0), ("K", 1 / 3, -1 / 3, 0), ("G", 0, 0, 0)],
    "K′–Γ–K": [("K'", -1 / 3, 1 / 3, 0), ("G", 0, 0, 0), ("K", 1 / 3, -1 / 3, 0)],
}
KSETS = {"K and K′": [(1 / 3, -1 / 3, 0), (-1 / 3, 1 / 3, 0)], "Γ (folded supercells)": [(0, 0, 0)]}
TASKS = [("bands", "Band structure"), ("response", "Band-edge moments, g, Berry curvature, optics"),
         ("berrymap", "Berry curvature map and Chern number"), ("stern_check", "Sternheimer check"),
         ("scc", "SCC-DFTB: energy, charges, spins, forces"), ("opt", "Geometry optimisation (fixed lattice)"),
         ("force_check", "SCC-DFTB: forces vs finite differences"), ("md", "Molecular dynamics (SCC-DFTB)")]


def fnum(v, nd=6):
    return f"{v:.{nd}g}"


def mono_font():
    f = QtGui.QFontDatabase.systemFont(QtGui.QFontDatabase.SystemFont.FixedFont)
    f.setPointSize(max(f.pointSize(), 11))
    return f


class Canvas(FigureCanvasQTAgg):
    def __init__(self, parent=None, w=6, h=5):
        self.fig = Figure(figsize=(w, h), constrained_layout=True)
        super().__init__(self.fig)
        self.setParent(parent)


def plot_box(parent, canvas):
    """a plot on a light journal page (the rest of the interface is dark)"""
    box = QtWidgets.QWidget(parent)
    pal = box.palette()                                # light page: matplotlib then draws dark toolbar icons
    pal.setColor(QtGui.QPalette.ColorRole.Window, QtGui.QColor(theme.PAPER))
    pal.setColor(QtGui.QPalette.ColorRole.WindowText, QtGui.QColor("#1c1a16"))
    pal.setColor(QtGui.QPalette.ColorRole.Button, QtGui.QColor(theme.PAPER))
    pal.setColor(QtGui.QPalette.ColorRole.ButtonText, QtGui.QColor("#1c1a16"))
    box.setPalette(pal)
    lay = QtWidgets.QVBoxLayout(box)
    lay.setContentsMargins(0, 0, 0, 0)
    lay.addWidget(NavigationToolbar2QT(canvas, box))
    lay.addWidget(canvas, 1)
    return theme.journal_frame(parent, box)


# ===================================================================== dialogs
class MonolayerDialog(QtWidgets.QDialog):
    def __init__(self, parent=None):
        super().__init__(parent)
        self.setWindowTitle("Build TMD monolayer")
        form = QtWidgets.QFormLayout(self)
        self.metal = QtWidgets.QComboBox(); self.metal.addItems(["Mo", "W", "Cr"])
        self.chalc = QtWidgets.QComboBox(); self.chalc.addItems(["S", "Se", "Te"])
        self.a = QtWidgets.QDoubleSpinBox(); self.a.setRange(2.0, 6.0); self.a.setDecimals(4); self.a.setSuffix(" Å")
        self.h = QtWidgets.QDoubleSpinBox(); self.h.setRange(1.0, 6.0); self.h.setDecimals(4); self.h.setSuffix(" Å")
        self.vac = QtWidgets.QDoubleSpinBox(); self.vac.setRange(5.0, 60.0); self.vac.setValue(20.0); self.vac.setSuffix(" Å")
        form.addRow("Metal", self.metal); form.addRow("Chalcogen", self.chalc)
        form.addRow("Lattice constant", self.a); form.addRow("Chalcogen height (X–X)", self.h); form.addRow("Vacuum", self.vac)
        bb = QtWidgets.QDialogButtonBox(QtWidgets.QDialogButtonBox.StandardButton.Ok | QtWidgets.QDialogButtonBox.StandardButton.Cancel)
        bb.accepted.connect(self.accept); bb.rejected.connect(self.reject)
        form.addRow(bb)
        self.metal.currentTextChanged.connect(self.defaults); self.chalc.currentTextChanged.connect(self.defaults)
        self.defaults()

    def defaults(self, *_):
        a, h = B.TMD.get((self.metal.currentText(), self.chalc.currentText()), (3.2, 3.2))
        self.a.setValue(a); self.h.setValue(h)

    def structure(self):
        return B.monolayer(self.metal.currentText(), self.chalc.currentText(), self.a.value(), self.h.value(), self.vac.value())


class TwistedDialog(QtWidgets.QDialog):
    def __init__(self, parent=None):
        super().__init__(parent)
        self.setWindowTitle("Build twisted heterobilayer")
        self.resize(760, 560)
        lay = QtWidgets.QVBoxLayout(self)
        top = QtWidgets.QGridLayout()
        self.bm = QtWidgets.QComboBox(); self.bm.addItems(["Mo", "W"])
        self.bx = QtWidgets.QComboBox(); self.bx.addItems(["S", "Se", "Te"])
        self.tm = QtWidgets.QComboBox(); self.tm.addItems(["Mo", "W"])
        self.tx = QtWidgets.QComboBox(); self.tx.addItems(["S", "Se", "Te"]); self.tx.setCurrentText("Se")
        self.ab = QtWidgets.QDoubleSpinBox(); self.at = QtWidgets.QDoubleSpinBox()
        for s in (self.ab, self.at):
            s.setRange(2.0, 6.0); s.setDecimals(4); s.setSuffix(" Å")
        self.maxat = QtWidgets.QSpinBox(); self.maxat.setRange(6, 20000); self.maxat.setValue(600)
        self.maxst = QtWidgets.QDoubleSpinBox(); self.maxst.setRange(0.001, 5.0); self.maxst.setValue(0.3); self.maxst.setSuffix(" %")
        self.gap = QtWidgets.QDoubleSpinBox(); self.gap.setRange(2.0, 6.0); self.gap.setValue(3.2); self.gap.setSuffix(" Å")
        top.addWidget(QtWidgets.QLabel("Bottom layer"), 0, 0); top.addWidget(self.bm, 0, 1); top.addWidget(self.bx, 0, 2)
        top.addWidget(QtWidgets.QLabel("a"), 0, 3); top.addWidget(self.ab, 0, 4)
        top.addWidget(QtWidgets.QLabel("Top layer"), 1, 0); top.addWidget(self.tm, 1, 1); top.addWidget(self.tx, 1, 2)
        top.addWidget(QtWidgets.QLabel("a"), 1, 3); top.addWidget(self.at, 1, 4)
        top.addWidget(QtWidgets.QLabel("Max. atoms"), 2, 0); top.addWidget(self.maxat, 2, 1)
        top.addWidget(QtWidgets.QLabel("Max. strain"), 2, 2); top.addWidget(self.maxst, 2, 3)
        top.addWidget(QtWidgets.QLabel("Interlayer gap"), 3, 0); top.addWidget(self.gap, 3, 1)
        self.find = QtWidgets.QPushButton("Find cells")
        top.addWidget(self.find, 3, 4)
        lay.addLayout(top)
        self.table = QtWidgets.QTableWidget(0, 5)
        self.table.setHorizontalHeaderLabels(["Atoms", "Twist (°)", "Type", "Partner (60° more)", "Strain (%)"])
        self.table.horizontalHeader().setSectionResizeMode(QtWidgets.QHeaderView.ResizeMode.Stretch)
        self.table.setSelectionBehavior(QtWidgets.QAbstractItemView.SelectionBehavior.SelectRows)
        self.table.setEditTriggers(QtWidgets.QAbstractItemView.EditTrigger.NoEditTriggers)
        lay.addWidget(self.table, 1)
        self.partner = QtWidgets.QCheckBox("Build the 60° partner (switches R ↔ H type)")
        lay.addWidget(self.partner)
        note = QtWidgets.QLabel("A TMD layer is threefold symmetric, so the twist is given modulo 120°: R type near 0°, "
                                "H type near 60°, with the deviation in the type column.")
        note.setWordWrap(True)
        lay.addWidget(note)
        bb = QtWidgets.QDialogButtonBox(QtWidgets.QDialogButtonBox.StandardButton.Ok | QtWidgets.QDialogButtonBox.StandardButton.Cancel)
        bb.button(QtWidgets.QDialogButtonBox.StandardButton.Ok).setText("Build")
        bb.accepted.connect(self.accept); bb.rejected.connect(self.reject)
        lay.addWidget(bb)
        self.cells = []
        for w in (self.bm, self.bx, self.tm, self.tx):
            w.currentTextChanged.connect(self.defaults)
        self.find.clicked.connect(self.search)
        self.defaults()

    def defaults(self, *_):
        self.ab.setValue(B.TMD.get((self.bm.currentText(), self.bx.currentText()), (3.2, 3.2))[0])
        self.at.setValue(B.TMD.get((self.tm.currentText(), self.tx.currentText()), (3.2, 3.2))[0])

    def search(self):
        self.cells = B.search(self.ab.value(), self.at.value(), self.maxat.value(), self.maxst.value())
        self.table.setRowCount(len(self.cells))
        for r, c in enumerate(self.cells):
            for col, txt in enumerate([str(c["atoms"]), f"{c['twist']:.3f}", c["type"], c["partner"], f"{c['strain']:+.3f}"]):
                self.table.setItem(r, col, QtWidgets.QTableWidgetItem(txt))
        if self.cells:
            self.table.selectRow(0)

    def result(self):
        rows = self.table.selectionModel().selectedRows() if self.table.selectionModel() else []
        r = rows[0].row() if rows else 0
        if not self.cells:
            return None
        c = self.cells[r]
        hb = B.TMD.get((self.bm.currentText(), self.bx.currentText()), (3.2, 3.2))[1]
        ht = B.TMD.get((self.tm.currentText(), self.tx.currentText()), (3.2, 3.2))[1]
        return B.twisted((self.bm.currentText(), self.bx.currentText()), (self.tm.currentText(), self.tx.currentText()),
                         self.ab.value(), self.at.value(), c["ij"], c["kl"], self.partner.isChecked(), hb, ht, self.gap.value())


# ===================================================================== tabs
class StructureTab(QtWidgets.QWidget):
    changed = Signal(object)

    def __init__(self, main):
        super().__init__()
        self.main = main
        self.structure = None
        self.folds = None
        self.source = ""
        lay = QtWidgets.QHBoxLayout(self)
        left = QtWidgets.QVBoxLayout(); left.setSpacing(4)
        self.view = QtWidgets.QComboBox(); self.view.addItems(["3D (splats)", "top (xy)", "side (xz)", "3D scatter"])
        self.view.setToolTip("how to show the structure")
        self.build = BuildPanel(self)
        self.splat = SplatPanel(self)
        self.build.row.addWidget(self.view)
        self.build.row.addWidget(self.splat.b_display)        # show / hide the display settings
        self.build.row.addWidget(self.splat.b_viewmenu)       # reset / top / side views, save image
        left.addWidget(self.build.bar)
        self.stack = QtWidgets.QStackedWidget()
        self.canvas = Canvas(self, 7, 6)
        self.stack.addWidget(self.splat); self.stack.addWidget(plot_box(self, self.canvas))
        self.splat.setToolTip("click: select · shift/cmd-click: add to selection · A: add-atom tool · S: select tool · "
                              "Del: delete · Esc: clear · Ctrl+Z / Ctrl+Shift+Z: undo / redo · drag: rotate · "
                              "right-drag: pan · wheel: zoom · double-click: reset view")
        left.addWidget(self.stack, 1)
        lay.addLayout(left, 3)
        right = QtWidgets.QVBoxLayout()
        right.addWidget(self.build, 3)
        self.info = QtWidgets.QPlainTextEdit(); self.info.setReadOnly(True); self.info.setFont(mono_font())
        right.addWidget(self.info, 2)
        rw = QtWidgets.QWidget(); rw.setLayout(right)
        rs = theme.scrolled(rw); rs.setMinimumWidth(270); rs.setMaximumWidth(380)
        lay.addWidget(rs, 1)
        self.view.currentIndexChanged.connect(self.draw)
        self.splat.atom_clicked.connect(self.build.clicked)
        self.build.edited.connect(self.apply_edit)
        self.build.selection_changed.connect(self.splat.set_selection)
        for key, fn in (("Delete", self.build.delete_selected), ("Backspace", self.build.delete_selected),
                        ("Ctrl+Z", self.build.do_undo), ("Ctrl+Shift+Z", self.build.do_redo),
                        ("Ctrl+Y", self.build.do_redo), ("Escape", self.build.clear_selection),
                        ("Ctrl+A", self.build.select_all), ("A", lambda: self.build.t_add.setChecked(True)),
                        ("S", lambda: self.build.t_select.setChecked(True))):
            sc = QtGui.QShortcut(QtGui.QKeySequence(key), self.splat)   # only while the 3D view has focus
            sc.setContext(Qt.ShortcutContext.WidgetWithChildrenShortcut)
            sc.activated.connect(fn)
        self.draw()

    def apply_edit(self, st, sel):
        """a builder edit: show it without resetting the view"""
        old = self.structure
        self.structure = st
        self.folds = None
        self.splat.selection = list(sel)
        if self.view.currentIndex() == 0:
            self.splat.structure = st
            self.splat.rebuild(reset=old is None or old.natoms == 0)
        else:
            self.draw()
        self.describe()
        if old is None or set(old.species()) != set(st.species()):
            self.changed.emit(st)

    def set_structure(self, st, folds=None, source=""):
        self.structure, self.folds = st, folds
        self.source = source
        self.splat.selection = []
        self.build.sel = []; self.build.refresh()
        self.draw(); self.describe()
        self.changed.emit(st)

    def open_gen(self):
        fn, _ = QtWidgets.QFileDialog.getOpenFileName(self, "Open geometry", self.main.start_dir(),
                                                      "Structures (*.gen *.xyz);;DFTB+ gen (*.gen);;xyz (*.xyz);;All files (*)")
        if fn:
            if self.structure is not None:
                self.build.push()
            self.set_structure(F.read_structure(fn), None, fn)

    def build_mono(self):
        d = MonolayerDialog(self)
        if d.exec():
            st = d.structure()
            self.set_structure(st, {"monolayer": (np.array([1 / 3, -1 / 3]), "K")}, "built monolayer")

    def build_twisted(self):
        d = TwistedDialog(self)
        if d.exec():
            res = d.result()
            if res is None:
                QtWidgets.QMessageBox.information(self, "Twisted bilayer", "Find cells first and select one.")
                return
            st, th, strain, folds = res
            self.set_structure(st, folds, f"built bilayer, twist {th:.3f}°, strain {strain:+.3f} %")

    def describe(self):
        st = self.structure
        if st is None or st.natoms == 0:
            self.info.setPlainText("No structure. Open a .gen / .xyz file, build a monolayer or bilayer, or start "
                                   "drawing: pick an element, choose [ add atom ] and click in the view.")
            return
        lines = [f"{st.natoms} atoms", "species: " + ", ".join(f"{s} {st.symbols.count(s)}" for s in st.species())]
        lay = st.layers()
        lines.append(f"layers (z gap > 2.5 Å): {lay.max() + 1}")
        for i in range(lay.max() + 1):
            idx = np.nonzero(lay == i)[0]
            sp = sorted(set(st.symbols[j] for j in idx))
            lines.append(f"  layer {i + 1}: {len(idx)} atoms ({'/'.join(sp)}), z = {st.xyz[idx, 2].mean():.2f} Å")
        if st.lattice is not None:
            a, b, c = (np.linalg.norm(v) for v in st.lattice)
            g = np.degrees(np.arccos(st.lattice[0] @ st.lattice[1] / (a * b)))
            lines += [f"a = {a:.4f} Å, b = {b:.4f} Å, c = {c:.4f} Å", f"γ = {g:.2f}°"]
        states = 0
        for s in st.symbols:
            lm = DEFAULT_SPECIES.get(s, ("p", None))[0]
            states += (F.LSYM.index(lm) + 1) ** 2
        lines.append(f"orbitals ≈ {states}, states with SOC ≈ {2 * states}")
        lines.append(f"dense matrices per k ≈ {12 * 16 * (2 * states) ** 2 / 1024 ** 3:.2f} GB")
        if self.folds:
            lines.append("")
            lines.append("K valleys fold onto (use these k in Response):")
            for lay_name, (f, lab) in self.folds.items():
                lines.append(f"  {lay_name}: {lab}  ({f[0]:.6f}, {f[1]:.6f}, 0)")
        if getattr(self, "source", ""):
            lines += ["", self.source]
        self.info.setPlainText("\n".join(lines))

    def draw(self, *_):
        st = self.structure
        if self.view.currentIndex() == 0:
            self.stack.setCurrentIndex(0)
            if getattr(self.splat, "structure", None) is not st:
                self.splat.set_structure(st)
            return
        self.stack.setCurrentIndex(1)
        fig = self.canvas.fig
        fig.clear()
        mode = {1: 1, 2: 2, 3: 0}[self.view.currentIndex()]
        if st is None or st.natoms == 0:
            ax = fig.add_subplot(111); ax.axis("off")
            ax.text(0.5, 0.5, "Open a .gen file or build a structure", ha="center", va="center", color="#777")
            self.canvas.draw_idle(); return
        if mode == 0:
            ax = fig.add_subplot(111, projection="3d")
        else:
            ax = fig.add_subplot(111)
        for s in st.species():
            m = np.array([x == s for x in st.symbols])
            P = st.xyz[m]
            c = ELEMENT_COLOURS.get(s, "#888888"); size = ELEMENT_SIZE.get(s, 40)
            if st.natoms > 600:
                size *= 0.35
            if mode == 0:
                ax.scatter(P[:, 0], P[:, 1], P[:, 2], s=size, c=c, label=s, depthshade=True, edgecolors="none")
            elif mode == 1:
                order = np.argsort(P[:, 2])
                ax.scatter(P[order, 0], P[order, 1], s=size, c=c, label=s, edgecolors="none")
            else:
                ax.scatter(P[:, 0], P[:, 2], s=size, c=c, label=s, edgecolors="none")
        if st.lattice is not None and mode in (0, 1):
            a, b = st.lattice[0], st.lattice[1]
            cell = np.array([[0, 0, 0], a, a + b, b, [0, 0, 0]])
            z0 = st.xyz[:, 2].min()
            if mode == 0:
                ax.plot(cell[:, 0], cell[:, 1], np.full(5, z0), color="#999", lw=1)
            else:
                ax.plot(cell[:, 0], cell[:, 1], color="#999", lw=1)
        if mode == 0:
            ax.set_xlabel("x (Å)"); ax.set_ylabel("y (Å)"); ax.set_zlabel("z (Å)")
            span = np.ptp(st.xyz, axis=0).max() or 1.0
            ctr = st.xyz.mean(0)
            ax.set_xlim(ctr[0] - span / 2, ctr[0] + span / 2); ax.set_ylim(ctr[1] - span / 2, ctr[1] + span / 2)
            ax.set_zlim(ctr[2] - span / 2, ctr[2] + span / 2)
        else:
            ax.set_aspect("equal"); ax.set_xlabel("x (Å)"); ax.set_ylabel("y (Å)" if mode == 1 else "z (Å)")
        ax.legend(loc="upper left", bbox_to_anchor=(1.02, 1.0), fontsize=9, frameon=False, borderaxespad=0)
        self.canvas.draw_idle()


class InputTab(QtWidgets.QWidget):
    def __init__(self, main):
        super().__init__()
        self.main = main
        outer = QtWidgets.QHBoxLayout(self)
        formw = QtWidgets.QWidget()
        form = QtWidgets.QVBoxLayout(formw)
        g1 = QtWidgets.QGroupBox("Calculation")
        f1 = QtWidgets.QFormLayout(g1)
        self.task = QtWidgets.QComboBox()
        for key, label in TASKS:
            self.task.addItem(f"{key}: {label}", key)
        self.prefix = QtWidgets.QLineEdit("skal")
        skf = QtWidgets.QHBoxLayout()
        self.skf = QtWidgets.QLineEdit(self.main.settings.value("skf_prefix", "qn13-main/"))
        self.b_skf = QtWidgets.QPushButton("Browse…")
        skf.addWidget(self.skf, 1); skf.addWidget(self.b_skf)
        self.sep = QtWidgets.QLineEdit("-"); self.suf = QtWidgets.QLineEdit(".skf")
        sepw = QtWidgets.QHBoxLayout(); sepw.addWidget(QtWidgets.QLabel("separator")); sepw.addWidget(self.sep)
        sepw.addWidget(QtWidgets.QLabel("suffix")); sepw.addWidget(self.suf)
        self.verbose = QtWidgets.QComboBox(); self.verbose.addItems(["0: quiet", "1: setup + progress", "2: + timings"])
        self.verbose.setCurrentIndex(1)
        self.pot = QtWidgets.QLineEdit(); self.pot.setPlaceholderText("optional: SCC potentials, one per atom (Ha)")
        f1.addRow("Task", self.task); f1.addRow("Output prefix", self.prefix)
        f1.addRow("SK files (folder or prefix)", skf); f1.addRow("File names", sepw)
        self.c_sccfirst = QtWidgets.QCheckBox("converge SCC charges first (bands, response, berrymap, stern_check)")
        self.c_sccfirst.setToolTip("Runs SCC-DFTB before the band-structure task and uses its potential.\n"
                                   "Charge, temperature, shell-resolved U and the k-point grid come from the SCC task page.")
        f1.addRow("Output detail", self.verbose); f1.addRow("SCC potentials", self.pot); f1.addRow(self.c_sccfirst)
        form.addWidget(g1)

        g2 = QtWidgets.QGroupBox("Elements and spin–orbit coupling")
        v2 = QtWidgets.QVBoxLayout(g2)
        row = QtWidgets.QHBoxLayout()
        self.soc = QtWidgets.QCheckBox("Spin–orbit coupling"); self.soc.setChecked(True)
        self.unit = QtWidgets.QComboBox(); self.unit.addItems(["mHa", "Ha", "eV"])
        row.addWidget(self.soc); row.addStretch(1); row.addWidget(QtWidgets.QLabel("ξ unit")); row.addWidget(self.unit)
        v2.addLayout(row)
        self.sp = QtWidgets.QTableWidget(0, 6)
        self.sp.setHorizontalHeaderLabels(["Element", "l max", "ξ s", "ξ p", "ξ d", "ξ f"])
        self.sp.horizontalHeader().setSectionResizeMode(QtWidgets.QHeaderView.ResizeMode.Stretch)
        self.sp.setMinimumHeight(120)
        v2.addWidget(self.sp)
        form.addWidget(g2)

        self.opts = QtWidgets.QStackedWidget()
        # bands
        wb = QtWidgets.QWidget(); fb = QtWidgets.QFormLayout(wb)
        self.path_preset = QtWidgets.QComboBox(); self.path_preset.addItems(list(PATHS) + ["Custom"])
        self.path = QtWidgets.QPlainTextEdit(); self.path.setFont(mono_font()); self.path.setMaximumHeight(100)
        self.npts = QtWidgets.QSpinBox(); self.npts.setRange(2, 2000); self.npts.setValue(60)
        self.grid = QtWidgets.QLineEdit("12 12 1")
        fb.addRow("Path preset", self.path_preset); fb.addRow("Path (label k1 k2 k3)", self.path)
        fb.addRow("Points per segment", self.npts); fb.addRow("Fermi-level grid", self.grid)
        # response / stern
        wr = QtWidgets.QWidget(); fr = QtWidgets.QFormLayout(wr)
        self.k_preset = QtWidgets.QComboBox(); self.k_preset.addItems(list(KSETS) + ["From structure folding", "Custom"])
        self.klist = QtWidgets.QPlainTextEdit(); self.klist.setFont(mono_font()); self.klist.setMaximumHeight(90)
        self.nshow = QtWidgets.QSpinBox(); self.nshow.setRange(1, 200); self.nshow.setValue(4)
        self.nwin = QtWidgets.QSpinBox(); self.nwin.setRange(4, 2000); self.nwin.setValue(16)
        self.lgap = QtWidgets.QDoubleSpinBox(); self.lgap.setRange(0.5, 10); self.lgap.setValue(2.5); self.lgap.setSuffix(" Å")
        fr.addRow("k-points preset", self.k_preset); fr.addRow("k-points (k1 k2 k3)", self.klist)
        fr.addRow("States per side of the gap", self.nshow); fr.addRow("Window (stern_check)", self.nwin)
        fr.addRow("Layer gap", self.lgap)
        # berrymap
        wm = QtWidgets.QWidget(); fm = QtWidgets.QFormLayout(wm)
        self.kval = QtWidgets.QLineEdit("0.333333333333333 -0.333333333333333 0")
        self.mapn = QtWidgets.QSpinBox(); self.mapn.setRange(5, 1001); self.mapn.setValue(81)
        self.chn = QtWidgets.QSpinBox(); self.chn.setRange(6, 600); self.chn.setValue(48)
        fm.addRow("Valley K (fractional)", self.kval); fm.addRow("Map points per side", self.mapn); fm.addRow("Chern grid", self.chn)
        # molecules: SCC-DFTB, spin, optimisation
        wd = QtWidgets.QWidget(); fd = QtWidgets.QFormLayout(wd)
        self.c_scc = QtWidgets.QCheckBox("self-consistent charges"); self.c_scc.setChecked(True)
        self.c_shell = QtWidgets.QCheckBox("shell-resolved Hubbard U")
        self.charge = QtWidgets.QDoubleSpinBox(); self.charge.setRange(-20, 20); self.charge.setDecimals(2)
        self.temp = QtWidgets.QDoubleSpinBox(); self.temp.setRange(0, 20000); self.temp.setDecimals(1); self.temp.setSuffix(" K")
        self.c_spin = QtWidgets.QCheckBox("spin polarisation (non-collinear; with SOC as well)")
        self.spin_w = QtWidgets.QPlainTextEdit(); self.spin_w.setFont(mono_font()); self.spin_w.setMaximumHeight(90)
        self.spin_w.setPlaceholderText("spin constants, one per line:  element  l  l'  W(Ha)\n"
                                       "U 3 3 -0.0100\nCl 1 1 -0.0150")
        self.init_spin = QtWidgets.QLineEdit(); self.init_spin.setPlaceholderText("initial moments  atom: mx my mz ; ...   e.g.  1: 0 0 3")
        self.kgrid = QtWidgets.QLineEdit("1 1 1"); self.kgrid.setToolTip("Monkhorst-Pack grid for periodic cells, e.g. 6 6 1")
        self.kshift = QtWidgets.QLineEdit("0 0 0"); self.kshift.setToolTip("grid shift: k = (j + shift) / n, e.g. 0.5 0.5 0")
        self.opt_method = QtWidgets.QComboBox(); self.opt_method.addItems(["bfgs", "fire"])
        self.md_thermo = QtWidgets.QComboBox(); self.md_thermo.addItems(["none", "nose-hoover", "langevin", "berendsen"])
        self.md_temp = QtWidgets.QDoubleSpinBox(); self.md_temp.setRange(0, 20000); self.md_temp.setValue(300); self.md_temp.setSuffix(" K")
        self.md_dt = QtWidgets.QDoubleSpinBox(); self.md_dt.setRange(0.01, 10); self.md_dt.setDecimals(3); self.md_dt.setValue(0.5)
        self.md_dt.setSuffix(" fs")
        self.md_steps = QtWidgets.QSpinBox(); self.md_steps.setRange(1, 10000000); self.md_steps.setValue(1000)
        self.md_tau = QtWidgets.QDoubleSpinBox(); self.md_tau.setRange(1, 1e6); self.md_tau.setValue(100); self.md_tau.setSuffix(" fs")
        self.md_print = QtWidgets.QSpinBox(); self.md_print.setRange(1, 1000000); self.md_print.setValue(10)
        self.md_seed = QtWidgets.QSpinBox(); self.md_seed.setRange(0, 2**31 - 1); self.md_seed.setValue(0)
        self.md_seed.setSpecialValueText("random")
        self.opt_fmax = QtWidgets.QLineEdit("1e-4")
        self.opt_steps = QtWidgets.QSpinBox(); self.opt_steps.setRange(1, 100000); self.opt_steps.setValue(200)
        self.opt_step = QtWidgets.QDoubleSpinBox(); self.opt_step.setRange(0.01, 2.0); self.opt_step.setValue(0.2); self.opt_step.setSuffix(" bohr")
        fd.addRow(self.c_scc); fd.addRow(self.c_shell); fd.addRow("Total charge", self.charge)
        fd.addRow("k-point grid (periodic)", self.kgrid); fd.addRow("k-grid shift", self.kshift)
        fd.addRow("Electronic temperature", self.temp); fd.addRow(self.c_spin); fd.addRow("Spin constants", self.spin_w)
        fd.addRow("Initial moments", self.init_spin); fd.addRow("Optimiser", self.opt_method)
        fd.addRow("Max |force| (Ha/bohr)", self.opt_fmax); fd.addRow("Max steps", self.opt_steps); fd.addRow("Max step", self.opt_step)
        fd.addRow(QtWidgets.QLabel("<b>Molecular dynamics</b>"))
        fd.addRow("Thermostat", self.md_thermo); fd.addRow("Temperature (start, bath)", self.md_temp)
        fd.addRow("Time step", self.md_dt); fd.addRow("Steps", self.md_steps); fd.addRow("Thermostat time constant", self.md_tau)
        fd.addRow("Write frame every", self.md_print); fd.addRow("Random seed", self.md_seed)
        note = QtWidgets.QLabel("Molecules (C .gen) and periodic cells (S/F .gen; Ewald sums, k-point grid above). "
                                "Optimisation moves atoms at a fixed lattice.")
        note.setWordWrap(True); fd.addRow(note)
        for w in (wb, wr, wm, wd):
            self.opts.addWidget(w)
        self.extra = QtWidgets.QPlainTextEdit(); self.extra.setFont(mono_font()); self.extra.setMaximumHeight(60)
        self.extra.setPlaceholderText("extra namelist lines (any task), e.g.  scc_tol = 1e-9")
        g3 = QtWidgets.QGroupBox("Task options")
        v3 = QtWidgets.QVBoxLayout(g3); v3.addWidget(self.opts); v3.addWidget(QtWidgets.QLabel("Extra input")); v3.addWidget(self.extra)
        form.addWidget(g3)
        form.addStretch(1)
        scroll = QtWidgets.QScrollArea(); scroll.setWidgetResizable(True); scroll.setWidget(formw)
        outer.addWidget(scroll, 3)

        right = QtWidgets.QVBoxLayout()
        right.addWidget(QtWidgets.QLabel("skal.in"))
        self.preview = QtWidgets.QPlainTextEdit(); self.preview.setReadOnly(True); self.preview.setFont(mono_font())
        right.addWidget(self.preview, 1)
        self.b_save = QtWidgets.QPushButton("Save to job")
        right.addWidget(self.b_save)
        outer.addLayout(right, 2)

        self.path.setPlainText(self.path_text(next(iter(PATHS.values()))))
        self.klist.setPlainText(self.k_text(next(iter(KSETS.values()))))
        self.set_species(["Mo", "S"])
        # signals
        self.task.currentIndexChanged.connect(self.task_changed)
        self.path_preset.currentTextChanged.connect(self.path_changed)
        self.k_preset.currentTextChanged.connect(self.k_changed)
        self.b_skf.clicked.connect(self.browse_skf)
        self.b_save.clicked.connect(self.main.save_job)
        for w in (self.prefix, self.skf, self.sep, self.suf, self.pot, self.grid, self.kval):
            w.textChanged.connect(self.update_preview)
        for w in (self.path, self.klist):
            w.textChanged.connect(self.update_preview)
        for w in (self.npts, self.nshow, self.nwin, self.mapn, self.chn):
            w.valueChanged.connect(self.update_preview)
        self.lgap.valueChanged.connect(self.update_preview)
        for w in (self.c_scc, self.c_shell, self.c_spin, self.c_sccfirst):
            w.toggled.connect(self.update_preview)
        self.md_thermo.currentIndexChanged.connect(self.update_preview)
        for w in (self.charge, self.temp, self.opt_steps, self.opt_step, self.md_temp, self.md_dt, self.md_steps, self.md_tau,
                  self.md_print, self.md_seed):
            w.valueChanged.connect(self.update_preview)
        for w in (self.init_spin, self.opt_fmax, self.kgrid, self.kshift):
            w.textChanged.connect(self.update_preview)
        for w in (self.spin_w, self.extra):
            w.textChanged.connect(self.update_preview)
        self.opt_method.currentIndexChanged.connect(self.update_preview)
        self.soc.toggled.connect(self.update_preview)
        self.unit.currentIndexChanged.connect(self.update_preview)
        self.verbose.currentIndexChanged.connect(self.update_preview)
        self.sp.itemChanged.connect(self.update_preview)
        self.task_changed()

    # ---- helpers
    @staticmethod
    def path_text(path):
        return "\n".join(f"{lab} {fnum(a, 15)} {fnum(b, 15)} {fnum(c, 15)}" for lab, a, b, c in path)

    @staticmethod
    def k_text(ks):
        return "\n".join(" ".join(fnum(v, 15) for v in k) for k in ks)

    def set_species(self, elements):
        self.sp.blockSignals(True)
        self.sp.setRowCount(len(elements))
        for r, el in enumerate(elements):
            lm, xi = DEFAULT_SPECIES.get(el, ("p", [0, 0, 0, 0]))
            lm = F.skf_lmax(self.skf.text(), el, self.sep.text() or "-", self.suf.text() or ".skf") or \
                 (lm if el in DEFAULT_SPECIES else F.guess_lmax(el))
            self.sp.setItem(r, 0, QtWidgets.QTableWidgetItem(el))
            box = QtWidgets.QComboBox(); box.addItems(list(F.LSYM)); box.setCurrentText(lm)
            box.currentIndexChanged.connect(self.update_preview)
            self.sp.setCellWidget(r, 1, box)
            for l in range(4):
                self.sp.setItem(r, 2 + l, QtWidgets.QTableWidgetItem(fnum(xi[l])))
        self.sp.blockSignals(False)
        self.update_preview()

    def species(self):
        out = []
        conv = {"mHa": 1e-3, "Ha": 1.0, "eV": 1.0 / HARTREE_EV}[self.unit.currentText()]
        for r in range(self.sp.rowCount()):
            it = self.sp.item(r, 0)
            el = it.text().strip() if it else ""
            if not el:
                continue
            lm = self.sp.cellWidget(r, 1).currentText()
            xi = []
            for l in range(4):
                c = self.sp.item(r, 2 + l)
                try:
                    xi.append(float(c.text()) * conv if c else 0.0)
                except ValueError:
                    xi.append(0.0)
            out.append((el, lm, xi))
        return out

    def task_key(self):
        return self.task.currentData()

    def task_changed(self, *_):
        t = self.task_key()
        self.opts.setCurrentIndex({"bands": 0, "response": 1, "stern_check": 1, "berrymap": 2, "scc": 3, "opt": 3,
                                   "force_check": 3, "md": 3}[t])
        if not self.prefix.text() or self.prefix.text() in ("skal", "bands", "response", "berrymap", "stern_check", "scc",
                                                              "opt", "force_check", "md"):
            self.prefix.setText(t)
        self.update_preview()

    def path_changed(self, name):
        if name in PATHS:
            self.path.setPlainText(self.path_text(PATHS[name]))

    def k_changed(self, name):
        if name in KSETS:
            self.klist.setPlainText(self.k_text(KSETS[name]))
        elif name == "From structure folding":
            folds = self.main.structure_tab.folds or {}
            ks = []
            for f, _ in folds.values():
                k = (float(f[0]), float(f[1]), 0.0)
                if k not in ks:
                    ks.append(k)
            if ks:
                self.klist.setPlainText(self.k_text(ks))

    def browse_skf(self):
        d = QtWidgets.QFileDialog.getExistingDirectory(self, "Folder with SK files", self.main.start_dir())
        if d:
            self.skf.setText(d.rstrip("/") + "/")
            self.main.settings.setValue("skf_prefix", self.skf.text())
            els = [it.text().strip() for it in (self.sp.item(r, 0) for r in range(self.sp.rowCount())) if it]
            if els:
                self.set_species(els)                 # lmax from the new SK files

    def params(self):
        t = self.task_key()
        p = dict(task=t, geometry=self.main.geometry_name(), skf_prefix=self.skf.text(), skf_separator=self.sep.text() or "-",
                 skf_suffix=self.suf.text() or ".skf", species=self.species(), soc=self.soc.isChecked(),
                 potential_file=self.pot.text().strip(), out_prefix=self.prefix.text().strip() or "skal",
                 verbose=self.verbose.currentIndex())
        if t == "bands":
            path = []
            for line in self.path.toPlainText().splitlines():
                w = line.replace(",", " ").split()
                if len(w) >= 4:
                    path.append((w[0], *(float(x) for x in w[1:4])))
            p.update(kpath=path, npts=self.npts.value(), grid=tuple(int(x) for x in self.grid.text().split()[:3]))
        elif t in ("response", "stern_check"):
            ks = []
            for line in self.klist.toPlainText().splitlines():
                w = line.replace(",", " ").split()
                if len(w) >= 3:
                    ks.append(tuple(float(x) for x in w[:3]))
            p.update(klist=ks, nshow=self.nshow.value(), nwin=self.nwin.value(), layer_gap=self.lgap.value())
        elif t == "berrymap":
            p.update(kvalley=tuple(float(x) for x in self.kval.text().split()[:3]), map_n=self.mapn.value(),
                     chern_n=self.chn.value())
        if t in ("scc", "opt", "force_check", "md") or self.c_sccfirst.isChecked():
            W = {}
            for line in self.spin_w.toPlainText().splitlines():
                w = line.replace(",", " ").split()
                if len(w) >= 4:
                    W.setdefault(w[0], {})[(int(w[1]), int(w[2]))] = float(w[3])
                    if w[1] != w[2]:
                        W[w[0]].setdefault((int(w[2]), int(w[1])), float(w[3]))
            init = {}
            for blk in self.init_spin.text().split(";"):
                if ":" in blk:
                    a, v = blk.split(":", 1)
                    vals = [float(x) for x in v.replace(",", " ").split()[:3]]
                    if len(vals) == 1:
                        vals = [0.0, 0.0, vals[0]]
                    init[int(a)] = vals
            fmax = float(self.opt_fmax.text()) if self.opt_fmax.text().strip() else 1e-4
            p.update(scc=self.c_scc.isChecked(), shell_resolved=self.c_shell.isChecked(), charge=self.charge.value(),
                     temperature=self.temp.value(), spin_pol=self.c_spin.isChecked(), spin_w=W, init_spin=init,
                     opt_method=self.opt_method.currentText(), opt_fmax=fmax, opt_steps=self.opt_steps.value(),
                     opt_maxstep=self.opt_step.value())
            p.update(kgrid=tuple(int(x) for x in self.kgrid.text().replace(",", " ").split()[:3]),
                     kshift=tuple(float(x) for x in self.kshift.text().replace(",", " ").split()[:3]),
                     scc_first=self.c_sccfirst.isChecked() and t not in ("scc", "opt", "force_check", "md"),
                     md_thermostat=self.md_thermo.currentText(), md_temp=self.md_temp.value(), md_dt=self.md_dt.value(),
                     md_steps=self.md_steps.value(), md_tau=self.md_tau.value(), md_print=self.md_print.value(),
                     md_seed=self.md_seed.value())
        p["extra"] = self.extra.toPlainText()
        return p

    def update_preview(self, *_):
        try:
            self.preview.setPlainText(F.write_namelist(self.params()))
        except Exception as exc:                       # incomplete edits while typing
            self.preview.setPlainText(f"! incomplete input: {exc}")

    def state(self):
        return dict(task=self.task_key(), prefix=self.prefix.text(), skf=self.skf.text(), sep=self.sep.text(),
                    suf=self.suf.text(), verbose=self.verbose.currentIndex(), pot=self.pot.text(), soc=self.soc.isChecked(),
                    unit=self.unit.currentText(),
                    species=[(el, lm, [x for x in xi]) for el, lm, xi in self.species_raw()],
                    path=self.path.toPlainText(), npts=self.npts.value(), grid=self.grid.text(),
                    klist=self.klist.toPlainText(), nshow=self.nshow.value(), nwin=self.nwin.value(),
                    lgap=self.lgap.value(), kval=self.kval.text(), mapn=self.mapn.value(), chn=self.chn.value(),
                    scc=self.c_scc.isChecked(), shell=self.c_shell.isChecked(), charge=self.charge.value(),
                    temp=self.temp.value(), spin=self.c_spin.isChecked(), spin_w=self.spin_w.toPlainText(),
                    init_spin=self.init_spin.text(), opt_method=self.opt_method.currentText(),
                    opt_fmax=self.opt_fmax.text(), opt_steps=self.opt_steps.value(), opt_step=self.opt_step.value(),
                    kgrid=self.kgrid.text(), kshift=self.kshift.text(), scc_first=self.c_sccfirst.isChecked(),
                    md=dict(th=self.md_thermo.currentText(), T=self.md_temp.value(), dt=self.md_dt.value(),
                            n=self.md_steps.value(), tau=self.md_tau.value(), pr=self.md_print.value(), seed=self.md_seed.value()),
                    extra=self.extra.toPlainText())

    def species_raw(self):
        out = []
        for r in range(self.sp.rowCount()):
            it = self.sp.item(r, 0)
            if not it or not it.text().strip():
                continue
            vals = []
            for l in range(4):
                c = self.sp.item(r, 2 + l)
                vals.append(c.text() if c else "0")
            out.append((it.text().strip(), self.sp.cellWidget(r, 1).currentText(), vals))
        return out

    def restore(self, s):
        i = self.task.findData(s.get("task", "bands"))
        if i >= 0:
            self.task.setCurrentIndex(i)
        self.prefix.setText(s.get("prefix", "skal")); self.skf.setText(s.get("skf", self.skf.text()))
        self.sep.setText(s.get("sep", "-")); self.suf.setText(s.get("suf", ".skf"))
        self.verbose.setCurrentIndex(s.get("verbose", 1)); self.pot.setText(s.get("pot", ""))
        self.soc.setChecked(s.get("soc", True)); self.unit.setCurrentText(s.get("unit", "mHa"))
        sp = s.get("species")
        if sp:
            self.sp.blockSignals(True)
            self.sp.setRowCount(len(sp))
            for r, (el, lm, vals) in enumerate(sp):
                self.sp.setItem(r, 0, QtWidgets.QTableWidgetItem(el))
                box = QtWidgets.QComboBox(); box.addItems(list(F.LSYM)); box.setCurrentText(lm)
                box.currentIndexChanged.connect(self.update_preview)
                self.sp.setCellWidget(r, 1, box)
                for l in range(4):
                    self.sp.setItem(r, 2 + l, QtWidgets.QTableWidgetItem(str(vals[l])))
            self.sp.blockSignals(False)
        self.path.setPlainText(s.get("path", self.path.toPlainText())); self.npts.setValue(s.get("npts", 60))
        self.grid.setText(s.get("grid", "12 12 1")); self.klist.setPlainText(s.get("klist", self.klist.toPlainText()))
        self.nshow.setValue(s.get("nshow", 4)); self.nwin.setValue(s.get("nwin", 16)); self.lgap.setValue(s.get("lgap", 2.5))
        self.kval.setText(s.get("kval", self.kval.text())); self.mapn.setValue(s.get("mapn", 81)); self.chn.setValue(s.get("chn", 48))
        self.c_scc.setChecked(s.get("scc", True)); self.c_shell.setChecked(s.get("shell", False))
        self.charge.setValue(s.get("charge", 0.0)); self.temp.setValue(s.get("temp", 0.0)); self.c_spin.setChecked(s.get("spin", False))
        self.spin_w.setPlainText(s.get("spin_w", "")); self.init_spin.setText(s.get("init_spin", ""))
        self.opt_method.setCurrentText(s.get("opt_method", "bfgs")); self.opt_fmax.setText(s.get("opt_fmax", "1e-4"))
        self.opt_steps.setValue(s.get("opt_steps", 200)); self.opt_step.setValue(s.get("opt_step", 0.2))
        self.kgrid.setText(s.get("kgrid", "1 1 1")); self.kshift.setText(s.get("kshift", "0 0 0"))
        self.c_sccfirst.setChecked(s.get("scc_first", False))
        md = s.get("md", {})
        self.md_thermo.setCurrentText(md.get("th", "none")); self.md_temp.setValue(md.get("T", 300.0))
        self.md_dt.setValue(md.get("dt", 0.5)); self.md_steps.setValue(md.get("n", 1000)); self.md_tau.setValue(md.get("tau", 100.0))
        self.md_print.setValue(md.get("pr", 10)); self.md_seed.setValue(md.get("seed", 0))
        self.extra.setPlainText(s.get("extra", ""))
        self.update_preview()


class RunTab(QtWidgets.QWidget):
    def __init__(self, main):
        super().__init__()
        self.main = main
        st = main.settings
        lay = QtWidgets.QVBoxLayout(self)
        g = QtWidgets.QGroupBox("Run on this computer")
        f = QtWidgets.QGridLayout(g)
        self.exe = QtWidgets.QLineEdit(st.value("skal_exe", "skal"))
        self.b_exe = QtWidgets.QPushButton("Browse…")
        self.mpi = QtWidgets.QCheckBox("MPI"); self.mpi.setChecked(st.value("use_mpi", "true") in (True, "true"))
        self.launcher = QtWidgets.QLineEdit(st.value("mpirun", "mpirun"))
        self.np = QtWidgets.QSpinBox(); self.np.setRange(1, 1024); self.np.setValue(int(st.value("np", 4)))
        f.addWidget(QtWidgets.QLabel("SKAL executable"), 0, 0); f.addWidget(self.exe, 0, 1, 1, 3); f.addWidget(self.b_exe, 0, 4)
        f.addWidget(self.mpi, 1, 0); f.addWidget(QtWidgets.QLabel("launcher"), 1, 1); f.addWidget(self.launcher, 1, 2)
        f.addWidget(QtWidgets.QLabel("processes"), 1, 3); f.addWidget(self.np, 1, 4)
        lay.addWidget(g)
        row = QtWidgets.QHBoxLayout()
        self.b_run = QtWidgets.QPushButton("Run job"); self.b_stop = QtWidgets.QPushButton("Stop"); self.b_stop.setEnabled(False)
        self.progress = QtWidgets.QProgressBar(); self.progress.setRange(0, 1); self.progress.setValue(0)
        self.status = QtWidgets.QLabel("Idle")
        row.addWidget(self.b_run); row.addWidget(self.b_stop); row.addWidget(self.progress, 1); row.addWidget(self.status)
        lay.addLayout(row)
        self.log = QtWidgets.QPlainTextEdit(); self.log.setReadOnly(True); self.log.setFont(mono_font())
        self.log.setMaximumBlockCount(200000)
        lay.addWidget(self.log, 1)
        self.proc = None
        self.items = {}
        self.b_exe.clicked.connect(self.browse)
        self.b_run.clicked.connect(self.run)
        self.b_stop.clicked.connect(self.stop)

    def browse(self):
        fn, _ = QtWidgets.QFileDialog.getOpenFileName(self, "SKAL executable", self.main.start_dir())
        if fn:
            self.exe.setText(fn)

    def run(self):
        job = self.main.save_job(quiet=True)
        if not job:
            return
        st = self.main.settings
        st.setValue("skal_exe", self.exe.text()); st.setValue("mpirun", self.launcher.text())
        st.setValue("np", self.np.value()); st.setValue("use_mpi", "true" if self.mpi.isChecked() else "false")
        exe = os.path.expanduser(self.exe.text().strip())
        serial_task = self.main.input_tab.task_key() in ("force_check",)        # finite differences run on one rank
        if self.mpi.isChecked() and self.np.value() > 1 and not serial_task:
            program, args = self.launcher.text().strip() or "mpirun", ["-np", str(self.np.value()), exe, "skal.in"]
        else:
            program, args = exe, ["skal.in"]
        self.log.clear()
        self.log.appendPlainText(f"$ cd {job}\n$ {program} {' '.join(args)}\n")
        self.items = {}
        self.progress.setRange(0, 0)                   # busy until the first progress line
        self.status.setText("Running")
        self.proc = QtCore.QProcess(self)
        self.proc.setWorkingDirectory(job)
        self.proc.setProcessChannelMode(QtCore.QProcess.ProcessChannelMode.MergedChannels)
        self.proc.readyReadStandardOutput.connect(self.read_output)
        self.proc.finished.connect(self.finished)
        self.proc.errorOccurred.connect(self.error)
        self.b_run.setEnabled(False); self.b_stop.setEnabled(True)
        self.proc.start(program, args)

    def read_output(self):
        text = bytes(self.proc.readAllStandardOutput()).decode(errors="replace")
        self.log.moveCursor(QtGui.QTextCursor.MoveOperation.End)
        self.log.insertPlainText(text)
        self.log.moveCursor(QtGui.QTextCursor.MoveOperation.End)
        m_last = None
        for m in F.PROGRESS.finditer(text):
            label, i, n = m.group(2), int(m.group(3)), int(m.group(4))
            m_last = (label, i, n)
            rec = self.items.setdefault(label, [0, n])     # highest index reached per stage
            rec[0] = max(rec[0], i)
        if self.items and m_last is not None:
            label, i, n = m_last
            total = sum(n for _, n in self.items.values())
            done = sum(i for i, _ in self.items.values())
            self.progress.setRange(0, total); self.progress.setValue(done)
            self.status.setText(f"Running: {label} {i} / {n}")

    def error(self, err):
        self.log.appendPlainText(f"\n[SKAL Studio] could not run the job ({err}). Check the executable and launcher paths.")

    def finished(self, code, status=None):
        self.b_run.setEnabled(True); self.b_stop.setEnabled(False)
        self.progress.setRange(0, 1); self.progress.setValue(1 if code == 0 else 0)
        self.status.setText("Finished" if code == 0 else f"Stopped (exit code {code})")
        job = self.main.job_dir
        if job:
            with open(os.path.join(job, "skal.log"), "w") as f:
                f.write(self.log.toPlainText())
        if code == 0:
            self.main.load_results(job)
            self.main.tabs.setCurrentWidget(self.main.results_tab)
        self.main.refresh_jobs()

    def stop(self):
        if self.proc is not None:
            self.proc.kill()


class ResultsTab(QtWidgets.QWidget):
    def __init__(self, main):
        super().__init__()
        self.main = main
        self.data = {}
        lay = QtWidgets.QVBoxLayout(self)
        bar = QtWidgets.QHBoxLayout()
        self.b_open = QtWidgets.QPushButton("Open output files…")
        self.loaded = QtWidgets.QLabel("No results loaded")
        bar.addWidget(self.b_open); bar.addWidget(self.loaded, 1)
        lay.addLayout(bar)
        self.tabs = QtWidgets.QTabWidget()
        lay.addWidget(self.tabs, 1)
        # bands
        wb = QtWidgets.QWidget(); vb = QtWidgets.QVBoxLayout(wb)
        cb = QtWidgets.QHBoxLayout()
        self.emin = QtWidgets.QDoubleSpinBox(); self.emin.setRange(-50, 50); self.emin.setValue(-3); self.emin.setSuffix(" eV")
        self.emax = QtWidgets.QDoubleSpinBox(); self.emax.setRange(-50, 50); self.emax.setValue(3); self.emax.setSuffix(" eV")
        self.spin = QtWidgets.QCheckBox("Colour by spin ⟨σz⟩"); self.spin.setChecked(True)
        cb.addWidget(QtWidgets.QLabel("E − E_F from")); cb.addWidget(self.emin); cb.addWidget(QtWidgets.QLabel("to")); cb.addWidget(self.emax)
        cb.addWidget(self.spin); cb.addStretch(1)
        vb.addLayout(cb)
        self.c_bands = Canvas(self, 7, 5)
        vb.addWidget(plot_box(self, self.c_bands), 1)
        self.tabs.addTab(wb, "bands")
        # band edges
        we = QtWidgets.QWidget(); ve = QtWidgets.QVBoxLayout(we)
        self.gx = QtWidgets.QLabel("Select a valence state (n ≤ 0) and a conduction state (n > 0) to get the exciton g-factor.")
        self.gx.setWordWrap(True); self.gx.setTextFormat(Qt.TextFormat.RichText)
        ve.addWidget(self.gx)
        self.t_edges = QtWidgets.QTableWidget()
        self.t_edges.setSelectionBehavior(QtWidgets.QAbstractItemView.SelectionBehavior.SelectRows)
        self.t_edges.setSelectionMode(QtWidgets.QAbstractItemView.SelectionMode.MultiSelection)
        self.t_edges.setEditTriggers(QtWidgets.QAbstractItemView.EditTrigger.NoEditTriggers)
        ve.addWidget(self.t_edges, 1)
        self.tabs.addTab(we, "band edges · g")
        # optics
        self.t_opt = QtWidgets.QTableWidget()
        self.t_opt.setEditTriggers(QtWidgets.QAbstractItemView.EditTrigger.NoEditTriggers)
        self.tabs.addTab(self.t_opt, "optics")
        # berry
        wm = QtWidgets.QWidget(); vm = QtWidgets.QVBoxLayout(wm)
        cm = QtWidgets.QHBoxLayout()
        self.bq = QtWidgets.QComboBox()
        for key, lab in (("occ", "Ω, all occupied states"), ("v", "Ω, top valence state"), ("c", "Ω, lowest conduction state"),
                         ("spin", "Spin Berry curvature")):
            self.bq.addItem(lab, key)
        cm.addWidget(QtWidgets.QLabel("Quantity")); cm.addWidget(self.bq); cm.addStretch(1)
        vm.addLayout(cm)
        self.c_berry = Canvas(self, 6, 5)
        vm.addWidget(plot_box(self, self.c_berry), 1)
        self.tabs.addTab(wm, "berry")
        # molecules: energies, charges, moments, forces + optimisation history
        wsc = QtWidgets.QWidget(); vsc = QtWidgets.QVBoxLayout(wsc)
        self.scc_sum = QtWidgets.QLabel("No SCC results loaded"); self.scc_sum.setTextFormat(Qt.TextFormat.RichText)
        self.scc_sum.setWordWrap(True); self.scc_sum.setTextInteractionFlags(Qt.TextInteractionFlag.TextSelectableByMouse)
        vsc.addWidget(self.scc_sum)
        self.t_scc = QtWidgets.QTableWidget(); self.t_scc.setEditTriggers(QtWidgets.QAbstractItemView.EditTrigger.NoEditTriggers)
        vsc.addWidget(self.t_scc, 1)
        self.tabs.addTab(wsc, "energy · charges · forces")
        wop = QtWidgets.QWidget(); vop = QtWidgets.QVBoxLayout(wop)
        self.c_opt = Canvas(self, 7, 4)
        vop.addWidget(plot_box(self, self.c_opt), 1)
        self.b_use_geo = QtWidgets.QPushButton("Use optimised geometry in the Structure tab")
        self.b_use_geo.clicked.connect(lambda: self.use_geometry("opt"))
        vop.addWidget(self.b_use_geo)
        self.tabs.addTab(wop, "optimisation")
        wmd = QtWidgets.QWidget(); vmd = QtWidgets.QVBoxLayout(wmd)
        self.c_md = Canvas(self, 7, 5)
        vmd.addWidget(plot_box(self, self.c_md), 1)
        self.b_use_md = QtWidgets.QPushButton("Use final MD geometry in the Structure tab")
        self.b_use_md.clicked.connect(lambda: self.use_geometry("md"))
        vmd.addWidget(self.b_use_md)
        self.tabs.addTab(wmd, "dynamics")
        self.traj = TrajectoryPanel(main, SplatPanel, Canvas, plot_box)
        self.tabs.addTab(self.traj, "trajectory")
        self.b_open.clicked.connect(self.open_files)
        for w in (self.emin, self.emax):
            w.valueChanged.connect(self.draw_bands)
        self.spin.toggled.connect(self.draw_bands)
        self.bq.currentIndexChanged.connect(self.draw_berry)
        self.t_edges.itemSelectionChanged.connect(self.update_gx)
        self.draw_bands(); self.draw_berry()

    def open_files(self):
        fns, _ = QtWidgets.QFileDialog.getOpenFileNames(self, "SKAL output files", self.main.start_dir(),
                                                        "SKAL outputs (*.dat *.xyz);;All files (*)")
        self.load_files(fns)

    def load_files(self, fns):
        names = []
        trajs = []
        for fn in fns:
            try:
                text = open(fn).read()
            except OSError:
                continue
            if fn.endswith(".xyz"):
                trajs.append(fn)
            k = F.kind_of(text)
            if k == "bands":
                self.data["bands"] = F.parse_bands(text)
            elif k == "response":
                self.data["response"] = F.parse_table(text)
            elif k == "optical":
                self.data["optical"] = F.parse_table(text)
            elif k == "berry":
                self.data["berry"] = F.parse_berry(text)
            elif k == "scc":
                self.data["scc"] = F.parse_scc(text)
            elif k == "traj":
                self.data["traj"] = F.parse_traj(text)
            elif k == "md":
                self.data["md"] = F.parse_md(text)
            elif fn.endswith(".xyz"):
                names.append(os.path.basename(fn)); continue
            else:
                continue
            names.append(os.path.basename(fn))
        # trajectory viewer: an MD trajectory if there is one, else the optimisation path, else any xyz
        trajs.sort(key=lambda f: (not f.endswith("_md.xyz"), not f.endswith("_opt.xyz")))
        traj_ok = bool(trajs) and self.traj.load(trajs[0], self.data.get("md") if trajs[0].endswith("_md.xyz") else None)
        if names:
            self.loaded.setText("Loaded: " + ", ".join(names))
        self.draw_bands(); self.fill_edges(); self.fill_optics(); self.draw_berry(); self.fill_scc(); self.draw_opt()
        self.draw_md()
        if traj_ok and self.traj.kind == "md" and names:
            self.tabs.setCurrentWidget(self.traj)
            return
        for key, idx in (("md", 6), ("traj", 5), ("scc", 4), ("bands", 0), ("response", 1), ("optical", 2), ("berry", 3)):
            if key in self.data and names:
                self.tabs.setCurrentIndex(idx)
                break

    # ---- molecules
    def fill_scc(self):
        d = self.data.get("scc"); t = self.t_scc
        if d is None:
            t.setRowCount(0); return
        E = d["energies"]; ev = HARTREE_EV
        main = E.get("mermin_free_energy", E.get("total_energy", 0.0))
        parts = [f"<b>Free energy {main:.10f} Ha</b> ({main * ev:.6f} eV)" + ("" if d["converged"] else
                 " &nbsp;<span style='color:#c0392b'>SCC not converged</span>")]
        for key, lab in (("total_energy", "total"), ("h0_energy", "H0 + SOC"), ("scc_energy", "SCC"),
                         ("spin_energy", "spin"), ("repulsive", "repulsive"), ("fermi_level", "E_F")):
            if key in E:
                parts.append(f"{lab} {E[key]:.8f}")
        self.scc_sum.setText(parts[0] + "<br>" + " · ".join(parts[1:]) + " (Ha)")
        heads = ["atom", "element", "charge (e)", "net charge", "mx", "my", "mz", "Fx (eV/Å)", "Fy", "Fz", "|F|"]
        t.setColumnCount(len(heads)); t.setHorizontalHeaderLabels(heads); t.setRowCount(len(d["atoms"]))
        conv = HARTREE_EV / 0.529177210903
        for r, a in enumerate(d["atoms"]):
            f = np.array(a["f"]) * conv
            vals = [str(a["atom"]), a["sym"], f"{a['q']:.5f}", f"{a['net']:+.5f}"] + [f"{x:+.4f}" for x in a["m"]] + \
                   [f"{x:+.5f}" for x in f] + [f"{np.linalg.norm(f):.5f}"]
            for c, v in enumerate(vals):
                it = QtWidgets.QTableWidgetItem(v)
                it.setTextAlignment(int(Qt.AlignmentFlag.AlignRight | Qt.AlignmentFlag.AlignVCenter))
                t.setItem(r, c, it)
        t.resizeColumnsToContents()

    def draw_opt(self):
        fig = self.c_opt.fig; fig.clear()
        fr = self.data.get("traj")
        if not fr:
            ax = fig.add_subplot(111); ax.axis("off")
            ax.text(0.5, 0.5, "No optimisation trajectory loaded", ha="center", va="center", color="#777")
            self.c_opt.draw_idle(); return
        E = np.array([f["E"] for f in fr]); Fm = np.array([f["fmax"] for f in fr])
        ax1 = fig.add_subplot(121); ax2 = fig.add_subplot(122)
        ax1.plot((E - E[-1]) * HARTREE_EV, "o-", color="#1d5d86", ms=3)
        ax1.set_xlabel("step"); ax1.set_ylabel(r"$E-E_\mathrm{final}$ (eV)")
        ax2.semilogy(Fm, "o-", color="#c0432c", ms=3)
        ax2.set_xlabel("step"); ax2.set_ylabel(r"max $|F|$ (Ha/bohr)")
        ax1.set_title(f"{len(fr) - 1} steps, E = {E[-1]:.8f} Ha", loc="left", fontsize=10)
        self.c_opt.draw_idle()

    def use_geometry(self, kind="opt"):
        """Final geometry of an optimisation or MD run: <prefix>_opt.gen / <prefix>_md_final.gen (keeps the lattice),
        else the last trajectory frame (molecules)."""
        job = self.main.job_dir
        if job and os.path.isdir(job):
            inp = os.path.join(job, "skal.in")
            prefix = F.read_namelist_prefix(open(inp).read())[0] if os.path.exists(inp) else "skal"
            fn = os.path.join(job, prefix + ("_opt.gen" if kind == "opt" else "_md_final.gen"))
            if os.path.exists(fn):
                self.main.structure_tab.set_structure(F.read_gen(fn), None, os.path.basename(fn))
                self.main.tabs.setCurrentWidget(self.main.structure_tab)
                return
        fr = self.data.get("traj")
        if kind != "opt" or not fr:
            return
        last = fr[-1]
        st = F.Structure(last["symbols"], last["xyz"], None)
        self.main.structure_tab.set_structure(st, None, "optimised geometry (last trajectory frame)")
        self.main.tabs.setCurrentWidget(self.main.structure_tab)

    def draw_md(self):
        fig = self.c_md.fig; fig.clear()
        d = self.data.get("md")
        if d is None or len(d["t"]) == 0:
            ax = fig.add_subplot(111); ax.axis("off")
            ax.text(0.5, 0.5, "No MD run loaded", ha="center", va="center", color="#777")
            self.c_md.draw_idle(); return
        t = d["t"]
        ax1 = fig.add_subplot(311); ax2 = fig.add_subplot(312, sharex=ax1); ax3 = fig.add_subplot(313, sharex=ax1)
        ax1.plot(t, (d["epot"] - d["epot"][0]) * HARTREE_EV, color="#1d5d86", lw=1)
        ax1.set_ylabel(r"$E_\mathrm{pot}-E_\mathrm{pot}(0)$ (eV)")
        ax2.plot(t, d["T"], color="#c0432c", lw=1)
        if d.get("T0"):
            ax2.axhline(d["T0"], color="#777", lw=0.8, ls="--")
        n = len(t)
        ax2.set_ylabel("T (K)")
        ax3.plot(t, (d["econs"] - d["econs"][0]) * HARTREE_EV * 1000 / max(d["nat"], 1), color="#2e7d4f", lw=1)
        ax3.set_ylabel("conserved drift (meV/atom)"); ax3.set_xlabel("time (fs)")
        ax1.set_title(f"{d['thermostat']}, {n - 1} steps, ⟨T⟩ (2nd half) {d['T'][n // 2:].mean():.1f} K",
                      loc="left", fontsize=10)
        for ax in (ax1, ax2):
            ax.tick_params(labelbottom=False)
        fig.tight_layout()
        self.c_md.draw_idle()

    # ---- bands
    def draw_bands(self, *_):
        fig = self.c_bands.fig; fig.clear()
        ax = fig.add_subplot(111)
        b = self.data.get("bands")
        if b is None:
            ax.axis("off"); ax.text(0.5, 0.5, "No band structure loaded", ha="center", va="center", color="#777")
            self.c_bands.draw_idle(); return
        x, E = b["x"], b["E"] - b["ef"]
        spin = self.spin.isChecked() and b["S"] is not None
        lc = None
        for j in range(E.shape[1]):
            if spin:
                seg = np.stack([np.column_stack([x[:-1], E[:-1, j]]), np.column_stack([x[1:], E[1:, j]])], axis=1)
                lc = LineCollection(seg, cmap="RdBu_r", norm=matplotlib.colors.Normalize(-1, 1), lw=1.6)
                lc.set_array(0.5 * (b["S"][:-1, j] + b["S"][1:, j]))
                ax.add_collection(lc)
            else:
                ax.plot(x, E[:, j], color="#1d5d86", lw=1.3)
        if spin and lc is not None:
            fig.colorbar(lc, ax=ax, pad=0.01, fraction=0.05).set_label(r"$\langle\sigma_z\rangle$")
        for lab, t in b["ticks"][1:-1]:
            ax.axvline(t, color="#9aa7b3", lw=0.7)
        ax.axhline(0, color="#9aa7b3", lw=0.8, ls="--")
        ax.set_xticks([t for _, t in b["ticks"]])
        ax.set_xticklabels([r"$\Gamma$" if l.upper() in ("G", "GAMMA") else l for l, _ in b["ticks"]])
        ax.set_xlim(x[0], x[-1]); ax.set_ylim(self.emin.value(), self.emax.value())
        ax.set_ylabel(r"$E - E_F$ (eV)")
        ax.set_title(f"E_F = {b['ef']:.4f} eV · {b['nstates']} states{' · SOC' if b['soc'] else ''}", loc="left", fontsize=10)
        self.c_bands.draw_idle()

    # ---- band edges
    def fill_edges(self):
        R = self.data.get("response")
        t = self.t_edges
        if R is None or R.size == 0:
            t.setRowCount(0); return
        nl = R.shape[1] - 8
        heads = ["k", "state", "E (eV)", "L itin", "L atom", "Σ", "g", "Ω (Å²)"] + [f"layer {i + 1}" for i in range(nl)]
        t.setColumnCount(len(heads)); t.setHorizontalHeaderLabels(heads)
        t.setRowCount(len(R))
        for r, row in enumerate(R):
            n = int(row[1])
            lab = f"c{'+' + str(n - 1) if n > 1 else ''}" if n > 0 else f"v{n if n < 0 else ''}"
            vals = [str(int(row[0])), lab, f"{row[2]:.4f}", f"{row[3]:.3f}", f"{row[4]:.3f}", f"{row[5]:.3f}",
                    f"{row[6]:.3f}", f"{row[7]:.3f}"] + [f"{w:.2f}" for w in row[8:]]
            for c, v in enumerate(vals):
                it = QtWidgets.QTableWidgetItem(v)
                it.setTextAlignment(int(Qt.AlignmentFlag.AlignRight | Qt.AlignmentFlag.AlignVCenter))
                if c == 1:
                    col = QtGui.QColor("#c0432c") if row[5] > 0.5 else QtGui.QColor("#2a64a8") if row[5] < -0.5 else QtGui.QColor("#777777")
                    it.setForeground(QtGui.QBrush(col))
                t.setItem(r, c, it)
        t.resizeColumnsToContents()
        self.update_gx()

    def update_gx(self):
        R = self.data.get("response")
        if R is None or R.size == 0:
            return
        rows = sorted({i.row() for i in self.t_edges.selectedIndexes()})
        vs = [r for r in rows if R[r, 1] <= 0]; cs = [r for r in rows if R[r, 1] > 0]
        if not vs or not cs:
            self.gx.setText("Select a valence state (n ≤ 0) and a conduction state (n > 0) to get the exciton g-factor "
                            "g<sub>X</sub> = 2(g<sub>c</sub> − g<sub>v</sub>).")
            return
        v, c = R[vs[-1]], R[cs[-1]]
        g = F.exciton_g(v, c)
        note = ("same spin (bright)" if g["bright"] else "opposite spin (dark)") + ("" if g["same_k"] else ", different k-points")
        self.gx.setText(f"<b>g<sub>X</sub> = {g['total']:.3f}</b> &nbsp; ({note}) &nbsp;&nbsp; "
                        f"atomic {g['atomic']:+.3f} · itinerant {g['itinerant']:+.3f} · spin {g['spin']:+.3f}")

    # ---- optics
    def fill_optics(self):
        O = self.data.get("optical")
        t = self.t_opt
        if O is None or O.size == 0:
            t.setRowCount(0); return
        heads = ["k", "v → c", "ΔE (eV)", "|P+|² (a.u.)", "|P−|² (a.u.)", "η"]
        t.setColumnCount(len(heads)); t.setHorizontalHeaderLabels(heads); t.setRowCount(len(O))
        for r, row in enumerate(O):
            vals = [str(int(row[0])), f"{int(row[1])} → {int(row[2])}", f"{row[3]:.4f}", f"{row[4]:.3e}", f"{row[5]:.3e}", f"{row[6]:+.3f}"]
            for c, v in enumerate(vals):
                it = QtWidgets.QTableWidgetItem(v)
                it.setTextAlignment(int(Qt.AlignmentFlag.AlignRight | Qt.AlignmentFlag.AlignVCenter))
                t.setItem(r, c, it)
        t.resizeColumnsToContents()

    # ---- berry
    def draw_berry(self, *_):
        fig = self.c_berry.fig; fig.clear()
        ax = fig.add_subplot(111)
        b = self.data.get("berry")
        if b is None:
            ax.axis("off"); ax.text(0.5, 0.5, "No Berry curvature map loaded", ha="center", va="center", color="#777")
            self.c_berry.draw_idle(); return
        Z = b["grids"][self.bq.currentData()]
        lim = np.nanpercentile(np.abs(Z), 99.5) or 1.0
        im = ax.imshow(Z, origin="lower", cmap="RdBu_r", vmin=-lim, vmax=lim,
                       extent=[b["kx"][0], b["kx"][-1], b["ky"][0], b["ky"][-1]], aspect="equal")
        fig.colorbar(im, ax=ax, fraction=0.05, pad=0.02).set_label("Å²")
        ax.set_xlabel(r"$k_x$ (1/Å)"); ax.set_ylabel(r"$k_y$ (1/Å)")
        ax.set_title(self.bq.currentText(), loc="left", fontsize=10)
        self.c_berry.draw_idle()


# ===================================================================== main window
class MainWindow(QtWidgets.QMainWindow):
    def __init__(self):
        super().__init__()
        self.settings = QtCore.QSettings("SKAL", "SKAL Studio")
        self.project_dir = self.settings.value("project_dir", "")
        self.job_dir = None
        self.setWindowTitle("SKAL Studio")
        scr = QtGui.QGuiApplication.primaryScreen().availableGeometry()   # fit the screen (laptops)
        self.resize(min(1380, int(0.94 * scr.width())), min(880, int(0.90 * scr.height())))
        self.setMinimumSize(760, 480)
        # project dock
        dock = QtWidgets.QDockWidget("", self)
        dock.setFeatures(QtWidgets.QDockWidget.DockWidgetFeature.NoDockWidgetFeatures)
        dock.setTitleBarWidget(QtWidgets.QWidget())          # no title bar: the logo heads the panel
        pw = QtWidgets.QWidget(); pl = QtWidgets.QVBoxLayout(pw)
        self.brand = theme.SideBrand(__version__)
        pl.addWidget(self.brand)
        self.b_light = QtWidgets.QPushButton("[ ☾ dark ]" if theme.LIGHT else "[ ☀ light ]")
        self.b_light.setToolTip("switch between the dark and the light theme (Ctrl+Shift+L)")
        self.b_light.clicked.connect(lambda: self.toggle_light())
        lr = QtWidgets.QHBoxLayout(); lr.addWidget(self.b_light); lr.addStretch(1)
        pl.addLayout(lr); pl.addSpacing(6)
        self.proj_label = QtWidgets.QLabel(); self.proj_label.setWordWrap(True)
        self.b_proj = QtWidgets.QPushButton("Open project folder…")
        self.jobs = QtWidgets.QListWidget()
        self.b_new = QtWidgets.QPushButton("New job"); self.b_refresh = QtWidgets.QPushButton("Refresh")
        row = QtWidgets.QHBoxLayout(); row.addWidget(self.b_new); row.addWidget(self.b_refresh)
        jl = QtWidgets.QLabel("jobs"); jl.setObjectName("acc")
        pl.addWidget(self.proj_label); pl.addWidget(self.b_proj); pl.addWidget(jl)
        pl.addWidget(self.jobs, 1); pl.addLayout(row)
        dock.setWidget(pw)
        dock.setMinimumWidth(230)
        self.jobs.setMinimumHeight(60)
        self.addDockWidget(Qt.DockWidgetArea.LeftDockWidgetArea, dock)
        # tabs
        self.tabs = QtWidgets.QTabWidget()
        self.structure_tab = StructureTab(self)
        self.input_tab = InputTab(self)
        self.run_tab = RunTab(self)
        self.results_tab = ResultsTab(self)
        self.tabs.addTab(self.structure_tab, "1 structure")
        self.tabs.addTab(theme.scrolled(self.input_tab), "2 input")      # long forms scroll on small screens
        self.tabs.addTab(self.run_tab, "3 run")
        self.tabs.addTab(self.results_tab, "4 results")
        self.setCentralWidget(self.tabs)
        for i in range(4):                             # keys 1-4 switch the main tabs, as in a terminal UI
            sc = QtGui.QShortcut(QtGui.QKeySequence(f"Alt+{i + 1}"), self)
            sc.activated.connect(lambda i=i: self.tabs.setCurrentIndex(i))
        self._make_menu()
        self.statusBar().showMessage(f"ready · skal studio {__version__} · {QT_API}")
        # signals
        self.b_proj.clicked.connect(self.choose_project)
        self.b_new.clicked.connect(self.new_job)
        self.b_refresh.clicked.connect(self.refresh_jobs)
        self.jobs.currentItemChanged.connect(self.job_selected)
        self.structure_tab.changed.connect(self.structure_changed)
        self.update_project_label(); self.refresh_jobs()
        theme.bracket_buttons(self)

    # ---- menu: themes
    def _make_menu(self):
        m = self.menuBar().addMenu("view")
        self.a_toggle = QtGui.QAction("switch dark / light", self)
        self.a_toggle.setShortcut(QtGui.QKeySequence("Ctrl+Shift+L"))
        self.a_toggle.triggered.connect(self.toggle_light)
        m.addAction(self.a_toggle)
        tm = m.addMenu("theme")
        self.theme_group = QtGui.QActionGroup(self)
        cur = self.settings.value("theme2", theme.DEFAULT)
        self.theme_actions = {}
        def add(menu, name, lab):
            a = QtGui.QAction(lab, self, checkable=True)
            a.setChecked(name == cur)
            a.triggered.connect(lambda _=False, n=name: self.set_theme(n))
            self.theme_group.addAction(a); menu.addAction(a); self.theme_actions[name] = a
        add(tm, "sunset", "sunset (dark)"); add(tm, "daylight", "daylight (light)")
        om = tm.addMenu("other")
        for name, lab in (("dark", "gold (dark)"), ("glass", "glass (translucent)"),
                          ("phosphor", "phosphor (green terminal)"), ("amber", "amber (retro terminal)")):
            add(om, name, lab)

    def toggle_light(self):
        cur = self.settings.value("theme2", theme.DEFAULT)
        self.set_theme(theme.PAIR.get(cur, "daylight" if not theme.LIGHT else "sunset"))

    def set_theme(self, name):
        was_glass = self.settings.value("theme2", theme.DEFAULT) == "glass"
        self.settings.setValue("theme2", name)
        theme.apply(QtWidgets.QApplication.instance(), name)
        if name in self.theme_actions:
            self.theme_actions[name].setChecked(True)
        self.brand.refresh()
        self.b_light.setText("[ ☾ dark ]" if theme.LIGHT else "[ ☀ light ]")
        self.update_project_label()
        for p in self.findChildren(SplatPanel):
            p.redraw()
        if (name == "glass") != was_glass:
            self.statusBar().showMessage("restart SKAL Studio to switch window translucency on/off", 8000)

    # ---- project and jobs
    def start_dir(self):
        return self.job_dir or self.project_dir or os.path.expanduser("~")

    def update_project_label(self):
        self.proj_label.setText(f"<span style='color:{theme.GOLD}'>project</span><br>{self.project_dir or 'none selected'}")

    def choose_project(self):
        d = QtWidgets.QFileDialog.getExistingDirectory(self, "Project folder", self.start_dir())
        if d:
            self.project_dir = d
            self.settings.setValue("project_dir", d)
            self.update_project_label(); self.refresh_jobs()

    def refresh_jobs(self):
        cur = self.job_dir
        self.jobs.blockSignals(True)
        self.jobs.clear()
        if self.project_dir and os.path.isdir(self.project_dir):
            for name in sorted(os.listdir(self.project_dir)):
                p = os.path.join(self.project_dir, name)
                if os.path.isdir(p) and (os.path.exists(os.path.join(p, "skal.in")) or os.path.exists(os.path.join(p, "studio.json"))):
                    status = "done" if os.path.exists(os.path.join(p, "skal.log")) else "new"
                    it = QtWidgets.QListWidgetItem(f"{name}   [{status}]")
                    it.setData(Qt.ItemDataRole.UserRole, p)
                    self.jobs.addItem(it)
                    if p == cur:
                        self.jobs.setCurrentItem(it)
        self.jobs.blockSignals(False)

    def new_job(self):
        if not self.project_dir:
            self.choose_project()
            if not self.project_dir:
                return
        name, ok = QtWidgets.QInputDialog.getText(self, "New job", "Job name")
        if not ok or not name.strip():
            return
        p = os.path.join(self.project_dir, name.strip().replace(" ", "_"))
        os.makedirs(p, exist_ok=True)
        self.job_dir = p
        self.save_job(quiet=True)
        self.refresh_jobs()

    def job_selected(self, item, _prev=None):
        if item is None:
            return
        p = item.data(Qt.ItemDataRole.UserRole)
        self.job_dir = p
        js = os.path.join(p, "studio.json")
        state = json.load(open(js)) if os.path.exists(js) else {}
        geo = state.get("geometry")
        if geo and os.path.exists(os.path.join(p, geo)):
            folds = state.get("folds")
            if folds:
                folds = {k: (np.array(v[0]), v[1]) for k, v in folds.items()}
            self.structure_tab.set_structure(F.read_gen(os.path.join(p, geo)), folds, os.path.join(p, geo))
        if state.get("input"):
            self.input_tab.restore(state["input"])
        log = os.path.join(p, "skal.log")
        self.run_tab.log.setPlainText(open(log).read() if os.path.exists(log) else "")
        self.load_results(p)
        self.setWindowTitle(f"SKAL Studio — {os.path.basename(p)}")

    def geometry_name(self):
        return "geometry.gen"

    def structure_changed(self, st):
        self.input_tab.set_species(st.species())

    def save_job(self, quiet=False):
        if not self.job_dir:
            self.new_job()
            if not self.job_dir:
                return None
        st = self.structure_tab.structure
        if st is None:
            QtWidgets.QMessageBox.warning(self, "Save job", "Open or build a structure first (Structure tab).")
            return None
        F.write_gen(os.path.join(self.job_dir, self.geometry_name()), st)
        with open(os.path.join(self.job_dir, "skal.in"), "w") as f:
            f.write(F.write_namelist(self.input_tab.params()))
        folds = self.structure_tab.folds
        state = dict(geometry=self.geometry_name(), input=self.input_tab.state(),
                     folds={k: [list(map(float, v[0])), v[1]] for k, v in folds.items()} if folds else None)
        with open(os.path.join(self.job_dir, "studio.json"), "w") as f:
            json.dump(state, f, indent=1)
        self.statusBar().showMessage(f"Saved {self.job_dir}", 4000)
        return self.job_dir

    def load_results(self, job):
        if not job or not os.path.isdir(job):
            return
        inp = os.path.join(job, "skal.in")
        prefix = F.read_namelist_prefix(open(inp).read())[0] if os.path.exists(inp) else None
        fns = []
        for name in sorted(os.listdir(job)):
            if (name.endswith(".dat") or name.endswith("_opt.xyz") or name.endswith("_md.xyz")) and \
                    (prefix is None or name.startswith(prefix + "_")):
                fns.append(os.path.join(job, name))
        self.results_tab.data = {}
        self.results_tab.load_files(fns)


def main(app=None, splash=None):
    if app is None:
        set_default_gl_format()
        app = QtWidgets.QApplication(sys.argv)
    print(f"SKAL Studio {__version__} ({QT_API}) from {os.path.dirname(os.path.abspath(__file__))}")
    if splash is None:                                 # started without __main__ (e.g. from a script)
        from . import splash as S
        if S.wanted(sys.argv):
            splash = S.AsciiSplash(__version__)
            splash.show()
            splash.message("starting …")
    app.setApplicationName("SKAL Studio")
    name = QtCore.QSettings("SKAL", "SKAL Studio").value("theme2", theme.DEFAULT)
    theme.apply(app, name)
    if splash:
        splash.message("building the main window …")
    w = MainWindow()
    if name == "glass":                               # see-through window (the desktop shows behind it)
        w.setAttribute(Qt.WidgetAttribute.WA_TranslucentBackground, True)
    args = [a for a in sys.argv[1:] if not a.startswith("--")]
    if args and os.path.isdir(args[0]):
        w.project_dir = os.path.abspath(args[0]); w.update_project_label(); w.refresh_jobs()
    if splash:
        splash.message("ready")
        splash.finish(w)
    else:
        w.show()
    sys.exit(app.exec())
