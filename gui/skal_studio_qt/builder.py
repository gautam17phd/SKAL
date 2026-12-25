"""Structure builder for SKAL Studio: select, add, delete, move and rotate atoms, insert fragments, set bond
lengths, change elements and the cell, with undo/redo.

The 3D view reports clicks (atom index or -1); BuildPanel turns them into edits of a formats.Structure and
hands the new structure back to the Structure tab."""
import numpy as np

from .app_qt import QtCore, QtGui, QtWidgets, Signal
from . import formats as F
from . import splat
from .theme import FlowLayout

Qt = QtCore.Qt

ELEMENTS = ["H", "C", "N", "O", "F", "S", "Cl", "Se", "Fe", "Mo", "W", "Th", "U", "Pu"]
ALL_ELEMENTS = ("H He Li Be B C N O F Ne Na Mg Al Si P S Cl Ar K Ca Sc Ti V Cr Mn Fe Co Ni Cu Zn Ga Ge As Se Br Kr "
                "Rb Sr Y Zr Nb Mo Tc Ru Rh Pd Ag Cd In Sn Sb Te I Xe Cs Ba La Ce Pr Nd Pm Sm Eu Gd Tb Dy Ho Er Tm Yb "
                "Lu Hf Ta W Re Os Ir Pt Au Hg Tl Pb Bi Po At Rn Fr Ra Ac Th Pa U Np Pu Am Cm Bk Cf").split()

# small molecules and fragments (angstrom), centred near the origin
_bz = [(1.39 * np.cos(np.radians(60 * k)), 1.39 * np.sin(np.radians(60 * k)), 0.0) for k in range(6)]
_bh = [(2.47 * np.cos(np.radians(60 * k)), 2.47 * np.sin(np.radians(60 * k)), 0.0) for k in range(6)]
_rcl = np.sqrt(2.55 ** 2 - 0.90 ** 2)
FRAGMENTS = {
    "H₂": (["H", "H"], [(0, 0, 0), (0.74, 0, 0)]),
    "H₂O": (["O", "H", "H"], [(0, 0, 0), (0.757, 0.586, 0), (-0.757, 0.586, 0)]),
    "NH₃": (["N", "H", "H", "H"], [(0, 0, 0.11), (0.94, 0, -0.27), (-0.47, 0.814, -0.27), (-0.47, -0.814, -0.27)]),
    "CH₄": (["C", "H", "H", "H", "H"], [(0, 0, 0), (0.629, 0.629, 0.629), (-0.629, -0.629, 0.629),
                                         (-0.629, 0.629, -0.629), (0.629, -0.629, -0.629)]),
    "CO₂": (["C", "O", "O"], [(0, 0, 0), (1.16, 0, 0), (-1.16, 0, 0)]),
    "benzene": (["C"] * 6 + ["H"] * 6, _bz + _bh),
    "UCl₃ (pyramidal)": (["U", "Cl", "Cl", "Cl"],
                         [(0, 0, 0.0)] + [(_rcl * np.cos(np.radians(a)), _rcl * np.sin(np.radians(a)), -0.90)
                                          for a in (0, 120, 240)]),
    "UO₂²⁺ (uranyl)": (["U", "O", "O"], [(0, 0, 0), (0, 0, 1.76), (0, 0, -1.76)]),
}


def bond_r(s):
    return splat.BOND_R.get(s, 1.2)


def copy_st(st):
    if st is None:
        return None
    return F.Structure(list(st.symbols), st.xyz.copy(), None if st.lattice is None else st.lattice.copy())


def angle(a, b, c):
    u, v = a - b, c - b
    return np.degrees(np.arccos(np.clip(u @ v / (np.linalg.norm(u) * np.linalg.norm(v)), -1, 1)))


def dihedral(p0, p1, p2, p3):
    b0, b1, b2 = p0 - p1, p2 - p1, p3 - p2
    b1n = b1 / np.linalg.norm(b1)
    v, w = b0 - (b0 @ b1n) * b1n, b2 - (b2 @ b1n) * b1n
    return np.degrees(np.arctan2(np.cross(b1n, v) @ w, v @ w))


def rotation(axis, deg):
    a = np.asarray(axis, float); a /= np.linalg.norm(a)
    t = np.radians(deg); K = np.array([[0, -a[2], a[1]], [a[2], 0, -a[0]], [-a[1], a[0], 0]])
    return np.eye(3) + np.sin(t) * K + (1 - np.cos(t)) * K @ K


class CellDialog(QtWidgets.QDialog):
    """Lattice vectors (rows, angstrom), a vacuum box around a molecule, or no cell."""
    def __init__(self, st, parent=None):
        super().__init__(parent)
        self.setWindowTitle("cell")
        self.st = st
        lay = QtWidgets.QVBoxLayout(self)
        self.tab = QtWidgets.QTableWidget(3, 3)
        self.tab.setHorizontalHeaderLabels(["x", "y", "z"]); self.tab.setVerticalHeaderLabels(["a", "b", "c"])
        L = st.lattice if st is not None and st.lattice is not None else np.eye(3) * 15.0
        for i in range(3):
            for j in range(3):
                self.tab.setItem(i, j, QtWidgets.QTableWidgetItem(f"{L[i, j]:.6f}"))
        lay.addWidget(QtWidgets.QLabel("lattice vectors (rows, Å)")); lay.addWidget(self.tab)
        row = QtWidgets.QHBoxLayout()
        self.vac = QtWidgets.QDoubleSpinBox(); self.vac.setRange(2, 60); self.vac.setValue(10); self.vac.setSuffix(" Å")
        b_box = QtWidgets.QPushButton("box with vacuum"); b_none = QtWidgets.QPushButton("no cell (molecule)")
        row.addWidget(b_box); row.addWidget(self.vac); row.addStretch(1); row.addWidget(b_none)
        lay.addLayout(row)
        self.scale = QtWidgets.QCheckBox("scale atom positions with the cell"); lay.addWidget(self.scale)
        bb = QtWidgets.QDialogButtonBox(QtWidgets.QDialogButtonBox.StandardButton.Ok |
                                        QtWidgets.QDialogButtonBox.StandardButton.Cancel)
        bb.accepted.connect(self.accept); bb.rejected.connect(self.reject); lay.addWidget(bb)
        self.choice = "table"
        b_box.clicked.connect(self._box); b_none.clicked.connect(self._none)

    def _box(self):
        if self.st is None or self.st.natoms == 0:
            return
        span = np.ptp(self.st.xyz, axis=0) + self.vac.value()
        for i in range(3):
            for j in range(3):
                self.tab.item(i, j).setText(f"{(span[i] if i == j else 0.0):.6f}")
        self.choice = "box"

    def _none(self):
        self.choice = "none"; self.accept()

    def lattice(self):
        if self.choice == "none":
            return None
        return np.array([[float(self.tab.item(i, j).text()) for j in range(3)] for i in range(3)])


class BuildPanel(QtWidgets.QWidget):
    """Tool bar + element row (toolbar()) and an edit/measure panel (this widget). Emits edited(Structure)."""
    edited = Signal(object, list)                      # new structure, new selection
    selection_changed = Signal(list)

    def __init__(self, tab):
        super().__init__()
        self.tab = tab                                 # the StructureTab (structure, splat view)
        self.sel = []
        self.undo, self.redo = [], []
        self.element = "C"
        self._build_toolbar()
        self._build_panel()

    # ------------------------------------------------------------------ widgets
    def _btn(self, text, tip="", checkable=False, name="tool"):
        b = QtWidgets.QPushButton(text); b.setObjectName(name); b.setToolTip(tip); b.setCheckable(checkable)
        return b

    def _build_toolbar(self):
        """one compact row: file ▾ · select · add · element ▾ · edit ▾ · undo · redo (the tab appends its view
        selector and the display toggle)"""
        self.bar = QtWidgets.QWidget()
        self.row = FlowLayout(self.bar, spacing=4)
        tab = self.tab
        # file menu
        self.b_file = self._btn("file ▾", "open, build or save a structure")
        fm = QtWidgets.QMenu(self.b_file)
        fm.addAction("open .gen / .xyz…", lambda: tab.open_gen())
        fm.addAction("monolayer…", lambda: tab.build_mono())
        fm.addAction("twisted bilayer…", lambda: tab.build_twisted())
        fm.addSeparator()
        fm.addAction("new (empty)", self.new_structure)
        fm.addAction("save as…", self.save_as)
        self.b_file.setMenu(fm)
        # tools
        self.t_select = self._btn("select", "click atoms to select (shift/cmd-click adds)   S   Esc: clear", True)
        self.t_add = self._btn("+ add", "click an atom to bond a new one to it; click empty space for a free atom   A", True)
        self.t_select.setChecked(True)
        grp = QtWidgets.QButtonGroup(self.bar); grp.setExclusive(True)
        grp.addButton(self.t_select); grp.addButton(self.t_add)
        # element: common ones first, then the whole table
        self.e_combo = QtWidgets.QComboBox()
        self.e_combo.setToolTip("element for new atoms and for edit ▸ set element")
        self.e_combo.addItems(ELEMENTS)
        self.e_combo.insertSeparator(len(ELEMENTS))
        self.e_combo.addItems([x for x in ALL_ELEMENTS if x not in ELEMENTS])
        self.e_combo.setCurrentText(self.element)
        self.e_combo.setMaxVisibleItems(20)
        self.e_combo.currentTextChanged.connect(lambda t: t and self.set_element(t))
        # edit menu
        self.b_edit = self._btn("edit ▾", "delete, change element, insert fragments, cell")
        em = QtWidgets.QMenu(self.b_edit)
        em.addAction("delete selected   Del", self.delete_selected)
        em.addAction("set element of selected", self.change_element)
        fr = em.addMenu("insert fragment")
        for name in FRAGMENTS:
            fr.addAction(name, lambda n=name: self.insert_fragment(n))
        em.addSeparator()
        em.addAction("select all   Ctrl+A", self.select_all)
        em.addAction("clear selection   Esc", self.clear_selection)
        em.addSeparator()
        em.addAction("cell…", self.edit_cell)
        em.addAction("supercell…", self.supercell)
        self.b_edit.setMenu(em)
        self.b_undo = self._btn("↶", "undo   Ctrl+Z"); self.b_redo = self._btn("↷", "redo   Ctrl+Shift+Z")
        lab = QtWidgets.QLabel("element"); lab.setObjectName("dim")
        for w in (self.b_file, self.t_select, self.t_add, lab, self.e_combo, self.b_edit, self.b_undo, self.b_redo):
            self.row.addWidget(w)
        self.b_undo.clicked.connect(self.do_undo); self.b_redo.clicked.connect(self.do_redo)

    def _build_panel(self):
        lay = QtWidgets.QVBoxLayout(self); lay.setContentsMargins(0, 0, 0, 0)
        def head(t):
            l = QtWidgets.QLabel(t); l.setObjectName("acc"); return l
        lay.addWidget(head("selection"))
        self.l_sel = QtWidgets.QLabel("nothing selected"); self.l_sel.setWordWrap(True)
        lay.addWidget(self.l_sel)
        g = QtWidgets.QGridLayout()
        self.pos = []
        for k, ax in enumerate("xyz"):
            sb = QtWidgets.QDoubleSpinBox(); sb.setRange(-1e4, 1e4); sb.setDecimals(4); sb.setSingleStep(0.05)
            sb.setKeyboardTracking(False); sb.valueChanged.connect(self.position_edited)
            sb.setButtonSymbols(QtWidgets.QAbstractSpinBox.ButtonSymbols.NoButtons)
            g.addWidget(QtWidgets.QLabel(ax), 0, 2 * k); g.addWidget(sb, 0, 2 * k + 1); self.pos.append(sb)
        lay.addLayout(g)
        lay.addWidget(head("move · rotate selection"))
        g2 = QtWidgets.QGridLayout()
        self.dvec = []
        for k, ax in enumerate("xyz"):
            sb = QtWidgets.QDoubleSpinBox(); sb.setRange(-100, 100); sb.setDecimals(3); sb.setSingleStep(0.1)
            sb.setButtonSymbols(QtWidgets.QAbstractSpinBox.ButtonSymbols.NoButtons)
            g2.addWidget(QtWidgets.QLabel("d" + ax), 0, 2 * k); g2.addWidget(sb, 0, 2 * k + 1); self.dvec.append(sb)
        self.b_move = QtWidgets.QPushButton("move"); g2.addWidget(self.b_move, 2, 0, 1, 3)
        self.rot_axis = QtWidgets.QComboBox(); self.rot_axis.addItems(["x", "y", "z", "view"])
        self.rot_ang = QtWidgets.QDoubleSpinBox(); self.rot_ang.setRange(-360, 360); self.rot_ang.setValue(15)
        self.rot_ang.setSuffix(" °")
        self.b_rot = QtWidgets.QPushButton("rotate")
        g2.addWidget(QtWidgets.QLabel("axis"), 1, 0); g2.addWidget(self.rot_axis, 1, 1)
        g2.addWidget(self.rot_ang, 1, 2, 1, 4); g2.addWidget(self.b_rot, 2, 3, 1, 3)
        lay.addLayout(g2)
        lay.addWidget(head("measure"))
        self.l_meas = QtWidgets.QLabel("select 2 atoms for a distance, 3 for an angle, 4 for a dihedral")
        self.l_meas.setWordWrap(True); lay.addWidget(self.l_meas)
        r = QtWidgets.QHBoxLayout()
        self.dist = QtWidgets.QDoubleSpinBox(); self.dist.setRange(0.3, 50); self.dist.setDecimals(3)
        self.dist.setSingleStep(0.01); self.dist.setSuffix(" Å")
        self.b_dist = QtWidgets.QPushButton("set distance")
        self.frag_move = QtWidgets.QCheckBox("move its group"); self.frag_move.setChecked(True)
        self.frag_move.setToolTip("move everything bonded to the second atom (not through the first one)")
        r.addWidget(self.dist); r.addWidget(self.b_dist)
        lay.addLayout(r); lay.addWidget(self.frag_move)
        lay.addWidget(head("checks"))
        self.l_chk = QtWidgets.QLabel(""); self.l_chk.setWordWrap(True); lay.addWidget(self.l_chk)
        lay.addStretch(1)
        self.b_move.clicked.connect(self.move_selected)
        self.b_rot.clicked.connect(self.rotate_selected)
        self.b_dist.clicked.connect(self.set_distance)
        self.refresh()

    # ------------------------------------------------------------------ state
    @property
    def st(self):
        return self.tab.structure

    def set_element(self, e):
        self.element = e
        if self.e_combo.currentText() != e:
            self.e_combo.blockSignals(True); self.e_combo.setCurrentText(e); self.e_combo.blockSignals(False)

    def push(self):
        self.undo.append((copy_st(self.st), list(self.sel)))
        del self.undo[:-200]
        self.redo.clear()

    def commit(self, st, sel):
        self.sel = [i for i in sel if st is not None and 0 <= i < st.natoms]
        self.edited.emit(st, self.sel)
        self.refresh()

    def do_undo(self):
        if not self.undo:
            return
        self.redo.append((copy_st(self.st), list(self.sel)))
        st, sel = self.undo.pop()
        self.commit(st, sel)

    def do_redo(self):
        if not self.redo:
            return
        self.undo.append((copy_st(self.st), list(self.sel)))
        st, sel = self.redo.pop()
        self.commit(st, sel)

    def clear_selection(self):
        self.sel = []
        self.selection_changed.emit(self.sel); self.refresh()

    def select_all(self):
        if self.st is not None:
            self.sel = list(range(self.st.natoms))
            self.selection_changed.emit(self.sel); self.refresh()

    # ------------------------------------------------------------------ clicks from the 3D view
    def clicked(self, i, add):
        if self.t_add.isChecked():
            self.add_atom(i)
            return
        if i < 0:
            if not add:
                self.sel = []
        elif add:
            self.sel = [j for j in self.sel if j != i] if i in self.sel else self.sel + [i]
        else:
            self.sel = [] if self.sel == [i] else [i]
        self.selection_changed.emit(self.sel); self.refresh()

    def _view_right(self):
        try:
            return self.tab.splat.cam.basis()[0]
        except Exception:
            return np.array([1.0, 0, 0])

    def add_atom(self, i):
        e = self.element
        st = copy_st(self.st)
        if st is None or st.natoms == 0:
            self.push()
            self.commit(F.Structure([e], [[0.0, 0.0, 0.0]]), [0])
            return
        if i < 0:                                      # free atom at the view centre
            try:
                p = np.array(self.tab.splat.cam.target, float)
            except Exception:
                p = st.xyz.mean(0)
            if np.min(np.linalg.norm(st.xyz - p, axis=1)) < 1.0:
                p = p + 2.0 * self._view_right()
        else:
            r0 = st.xyz[i]
            d = (bond_r(st.symbols[i]) + bond_r(e))
            v = st.xyz - r0; dist = np.linalg.norm(v, axis=1)
            nb = (dist > 1e-6) & (dist < 1.15 * (bond_r(st.symbols[i]) + np.array([bond_r(s) for s in st.symbols])))
            if nb.sum() == 1:                          # one neighbour: bend ~109.5°, in the screen plane
                n1 = v[nb][0] / dist[nb][0]
                try:
                    fwd = self.tab.splat.cam.basis()[2]
                except Exception:
                    fwd = np.array([0, 0, 1.0])
                ax = np.cross(n1, fwd)
                if np.linalg.norm(ax) < 1e-6:
                    ax = np.cross(n1, [1.0, 0, 0])
                u = rotation(ax, 70.5) @ (-n1)
            elif nb.any():
                u = -(v[nb] / dist[nb, None]).sum(0)
                if np.linalg.norm(u) < 0.3:            # symmetric surroundings: go perpendicular to a bond
                    u = np.cross(v[nb][0], self._view_right())
                    if np.linalg.norm(u) < 1e-6:
                        u = np.cross(v[nb][0], [0, 0, 1.0])
            else:
                u = self._view_right()
            p = r0 + d * u / np.linalg.norm(u)
        self.push()
        st.symbols.append(e); st.xyz = np.vstack([st.xyz, p])
        self.commit(st, [st.natoms - 1])               # the new atom stays selected: click it to grow a chain

    def delete_selected(self):
        if self.st is None or not self.sel:
            return
        self.push()
        keep = [k for k in range(self.st.natoms) if k not in set(self.sel)]
        st = F.Structure([self.st.symbols[k] for k in keep], self.st.xyz[keep], self.st.lattice)
        self.commit(st, [])

    def change_element(self):
        if self.st is None or not self.sel:
            return
        self.push()
        st = copy_st(self.st)
        for k in self.sel:
            st.symbols[k] = self.element
        self.commit(st, self.sel)

    def insert_fragment(self, name):
        syms, xyz = FRAGMENTS[name]
        xyz = np.array(xyz, float)
        st = copy_st(self.st)
        if st is None or st.natoms == 0:
            self.push()
            self.commit(F.Structure(syms, xyz - xyz.mean(0)), list(range(len(syms))))
            return
        right = self._view_right()
        if self.sel:
            anchor = st.xyz[self.sel].mean(0) + 4.0 * right
        else:
            ext = (st.xyz - st.xyz.mean(0)) @ right
            anchor = st.xyz.mean(0) + (ext.max() + 4.0) * right
        self.push()
        n0 = st.natoms
        st.symbols += list(syms); st.xyz = np.vstack([st.xyz, xyz - xyz.mean(0) + anchor])
        self.commit(st, list(range(n0, st.natoms)))

    def move_selected(self):
        if self.st is None or not self.sel:
            return
        dv = np.array([s.value() for s in self.dvec])
        self.push()
        st = copy_st(self.st); st.xyz[self.sel] += dv
        self.commit(st, self.sel)

    def rotate_selected(self):
        if self.st is None or not self.sel:
            return
        ax = self.rot_axis.currentText()
        axis = {"x": [1, 0, 0], "y": [0, 1, 0], "z": [0, 0, 1]}.get(ax)
        if axis is None:
            axis = self.tab.splat.cam.basis()[2]
        R = rotation(axis, self.rot_ang.value())
        self.push()
        st = copy_st(self.st)
        c = st.xyz[self.sel].mean(0)
        st.xyz[self.sel] = (st.xyz[self.sel] - c) @ R.T + c
        self.commit(st, self.sel)

    def position_edited(self, *_):
        if self.st is None or len(self.sel) != 1 or getattr(self, "_filling", False):
            return
        p = np.array([s.value() for s in self.pos])
        if np.allclose(p, self.st.xyz[self.sel[0]], atol=5e-5):
            return
        self.push()
        st = copy_st(self.st); st.xyz[self.sel[0]] = p
        self.commit(st, self.sel)

    def _group(self, st, i, j):
        """atoms reached from j through bonds without passing i (j's side of the i–j bond)"""
        P = splat.bonds(st.xyz, st.symbols)
        nb = {k: set() for k in range(st.natoms)}
        for a, b in P:
            nb[a].add(b); nb[b].add(a)
        seen, todo = {j}, [j]
        while todo:
            k = todo.pop()
            for m in nb[k]:
                if m == i and k == j:
                    continue
                if m not in seen:
                    seen.add(m); todo.append(m)
        return [j] if i in seen else sorted(seen)

    def set_distance(self):
        if self.st is None or len(self.sel) != 2:
            return
        i, j = self.sel
        st = copy_st(self.st)
        v = st.xyz[j] - st.xyz[i]; d = np.linalg.norm(v)
        shift = (self.dist.value() - d) * v / d
        grp = self._group(st, i, j) if self.frag_move.isChecked() else [j]
        self.push()
        st.xyz[grp] += shift
        self.commit(st, self.sel)

    def edit_cell(self):
        d = CellDialog(self.st, self)
        if not d.exec():
            return
        st = copy_st(self.st) or F.Structure([], np.zeros((0, 3)))
        L = d.lattice()
        self.push()
        if L is not None and d.scale.isChecked() and st.lattice is not None and st.natoms:
            frac = st.xyz @ np.linalg.inv(st.lattice)
            st.xyz = frac @ L
        if L is not None and d.choice == "box" and st.natoms:
            st.xyz = st.xyz - st.xyz.min(0) + 0.5 * np.diag(L) - 0.5 * np.ptp(st.xyz, axis=0)
        st.lattice = L
        self.commit(st, self.sel)

    def supercell(self):
        st = self.st
        if st is None or st.lattice is None:
            QtWidgets.QMessageBox.information(self, "supercell", "Set a periodic cell first (cell…).")
            return
        txt, ok = QtWidgets.QInputDialog.getText(self, "supercell", "repeats along a, b, c", text="2 2 1")
        if not ok:
            return
        try:
            n = [max(1, int(x)) for x in txt.replace(",", " ").split()[:3]]
        except ValueError:
            return
        sy, xs = [], []
        for i in range(n[0]):
            for j in range(n[1]):
                for k in range(n[2]):
                    sh = i * st.lattice[0] + j * st.lattice[1] + k * st.lattice[2]
                    sy += st.symbols; xs.append(st.xyz + sh)
        self.push()
        self.commit(F.Structure(sy, np.vstack(xs), st.lattice * np.array(n)[:, None]), [])

    def new_structure(self):
        if self.st is not None and self.st.natoms and QtWidgets.QMessageBox.question(
                self, "new structure", "Start an empty structure? (undo brings the current one back)") != \
                QtWidgets.QMessageBox.StandardButton.Yes:
            return
        self.push()
        self.commit(F.Structure([], np.zeros((0, 3))), [])

    def save_as(self):
        if self.st is None or self.st.natoms == 0:
            return
        fn, _ = QtWidgets.QFileDialog.getSaveFileName(self, "Save structure", self.tab.main.start_dir(),
                                                      "DFTB+ gen (*.gen);;xyz (*.xyz)")
        if not fn:
            return
        if fn.lower().endswith(".xyz"):
            F.write_xyz(fn, self.st)
        else:
            if not fn.lower().endswith(".gen"):
                fn += ".gen"
            F.write_gen(fn, self.st)
        self.tab.source = fn

    # ------------------------------------------------------------------ panel text
    def refresh(self):
        st = self.st
        self.b_undo.setEnabled(bool(self.undo)); self.b_redo.setEnabled(bool(self.redo))
        self._filling = True
        n = len(self.sel)
        for s in self.pos:
            s.setEnabled(n == 1)
        if st is None or n == 0:
            self.l_sel.setText("nothing selected — click atoms (shift-click to add)")
        else:
            names = ", ".join(f"{st.symbols[k]}{k + 1}" for k in self.sel[:8]) + (" …" if n > 8 else "")
            self.l_sel.setText(f"{n} selected: {names}")
            if n == 1:
                for s, x in zip(self.pos, st.xyz[self.sel[0]]):
                    s.setValue(float(x))
        self._filling = False
        msg = ""
        if st is not None and n >= 2:
            P = st.xyz[self.sel]
            if n == 2:
                d = np.linalg.norm(P[1] - P[0]); msg = f"distance {st.symbols[self.sel[0]]}{self.sel[0] + 1}–" \
                    f"{st.symbols[self.sel[1]]}{self.sel[1] + 1}  {d:.4f} Å"
                self.dist.blockSignals(True); self.dist.setValue(d); self.dist.blockSignals(False)
            elif n == 3:
                msg = f"angle {angle(*P):.2f}°   (at atom {self.sel[1] + 1})"
            elif n == 4:
                msg = f"dihedral {dihedral(*P):.2f}°"
            else:
                c = P.mean(0); msg = f"centroid ({c[0]:.3f}, {c[1]:.3f}, {c[2]:.3f}) Å"
        self.l_meas.setText(msg or "select 2 atoms for a distance, 3 for an angle, 4 for a dihedral")
        self.b_dist.setEnabled(n == 2)
        # checks: shortest distances, overlaps
        if st is None or st.natoms < 2:
            self.l_chk.setText(f"{0 if st is None else st.natoms} atoms")
            return
        X = st.xyz
        if st.natoms <= 1500:
            D = np.linalg.norm(X[:, None] - X[None], axis=2); np.fill_diagonal(D, np.inf)
            k = np.unravel_index(np.argmin(D), D.shape); dmin = D[k]
            over = int((D < 0.7).sum() // 2)
            txt = (f"{st.natoms} atoms · shortest {st.symbols[k[0]]}{k[0] + 1}–{st.symbols[k[1]]}{k[1] + 1} "
                   f"{dmin:.3f} Å")
            txt += f" · {over} overlapping pair(s) < 0.7 Å" if over else " · no overlaps"
        else:
            txt = f"{st.natoms} atoms"
        txt += " · periodic" if st.lattice is not None else " · molecule"
        if st.lattice is not None:
            txt += " (distances without periodic images)"
        self.l_chk.setText(txt)
