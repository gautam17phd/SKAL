"""Interactive Gaussian-splatting structure view for SKAL Studio.

GPU path: QOpenGLWidget + PyOpenGL (pip install PyOpenGL); falls back to the numpy renderer otherwise.
Mouse: left-drag rotate, right-drag (or shift + left) pan, wheel zoom, double-click reset, click an atom for its info.
"""
import numpy as np

from .app_qt import QtCore, QtGui, QtWidgets, Signal, QT_API
from . import splat
from . import theme
from . import basis as basislib
from .theme import FlowLayout

try:
    if QT_API == "PySide6":
        from PySide6.QtOpenGLWidgets import QOpenGLWidget
    else:
        from PyQt6.QtOpenGLWidgets import QOpenGLWidget
    import OpenGL.GL  # noqa: F401
    HAVE_GL = True
except Exception:                                      # no PyOpenGL or no Qt OpenGL module
    QOpenGLWidget = QtWidgets.QWidget
    HAVE_GL = False

Qt = QtCore.Qt


def set_default_gl_format():
    """Call before QApplication is created: OpenGL 4.1 core (what macOS provides)."""
    if not HAVE_GL:
        return
    fmt = QtGui.QSurfaceFormat()
    fmt.setVersion(4, 1)
    fmt.setProfile(QtGui.QSurfaceFormat.OpenGLContextProfile.CoreProfile)
    fmt.setSamples(4)                                  # smooth edges of the solid style
    fmt.setDepthBufferSize(24)                         # solid style: atoms and bonds intersect correctly
    QtGui.QSurfaceFormat.setDefaultFormat(fmt)


class _Interaction:
    """Mouse handling shared by the GPU and CPU views. Needs self.panel.
    Must come FIRST in the base list: the Qt widget classes define their own (empty) mouse handlers,
    which would otherwise shadow these."""

    def _init_interaction(self):
        self._last = None
        self._moved = False
        self.setMouseTracking(False)
        self.setFocusPolicy(Qt.FocusPolicy.StrongFocus)

    def mousePressEvent(self, e):
        self._last = e.position(); self._moved = False
        self._button = e.button()
        mods = e.modifiers()
        self._shift = bool(mods & (Qt.KeyboardModifier.ShiftModifier | Qt.KeyboardModifier.AltModifier))
        e.accept()

    def mouseMoveEvent(self, e):
        if self._last is None:
            return
        p = e.position(); dx, dy = p.x() - self._last.x(), p.y() - self._last.y()
        if abs(dx) + abs(dy) > 1:
            self._moved = True
        cam = self.panel.cam
        if self._button == Qt.MouseButton.LeftButton and not self._shift:
            cam.orbit(dx, dy)
        else:
            cam.pan(dx, dy, self.height())
        self._last = p
        self.panel.interacting(True)
        e.accept()

    def mouseReleaseEvent(self, e):
        if not self._moved and self._button == Qt.MouseButton.LeftButton:
            dpr = self.devicePixelRatioF()
            add = bool(e.modifiers() & (Qt.KeyboardModifier.ShiftModifier | Qt.KeyboardModifier.ControlModifier |
                                        Qt.KeyboardModifier.MetaModifier))
            self.panel.picked(e.position().x() * dpr, e.position().y() * dpr, add)
        self._last = None
        self.panel.interacting(False)

    def wheelEvent(self, e):
        self.panel.cam.zoom(e.angleDelta().y() / 120.0)
        self.panel.interacting(True); self.panel.interacting(False)

    def mouseDoubleClickEvent(self, e):
        self.panel.reset_view()


class GLView(_Interaction, QOpenGLWidget):
    failed = Signal(str)

    def __init__(self, panel):
        super().__init__(panel)
        self.panel = panel
        self.renderer = splat.GLSplatRenderer("330 core")
        self.ok = False
        self._init_interaction()

    def initializeGL(self):
        try:
            self.renderer.init()
            self.ok = True
        except Exception as exc:                        # shader or context problem -> CPU fallback
            self.ok = False
            QtCore.QTimer.singleShot(0, lambda: self.failed.emit(str(exc)))

    def paintGL(self):
        if not self.ok:
            return
        dpr = self.devicePixelRatioF()
        w, h = int(self.width() * dpr), int(self.height() * dpr)
        P = self.panel.projection(w, h)
        if P is not None:
            self.renderer.draw(P, w, h, self.panel.background(), self.panel.hardness(), self.panel.solid())

    def snapshot(self):
        return self.grabFramebuffer()


class CPUView(_Interaction, QtWidgets.QWidget):
    def __init__(self, panel):
        super().__init__(panel)
        self.panel = panel
        self._img = None
        self.fast = False
        self._init_interaction()
        self.setAttribute(Qt.WidgetAttribute.WA_OpaquePaintEvent)

    def render_array(self, scale=1.0):
        dpr = self.devicePixelRatioF() * scale
        w, h = max(int(self.width() * dpr), 8), max(int(self.height() * dpr), 8)
        if self.panel.scene is None:
            a = np.empty((h, w, 3), np.uint8); a[:] = (np.array(self.panel.background()) * 255).astype(np.uint8)
            return a
        P = self.panel.projection(w, h)
        return splat.cpu_render(self.panel.scene, self.panel.cam, w, h, self.panel.background(), proj=P,
                                hardness=self.panel.hardness(), solid=self.panel.solid())

    def paintEvent(self, e):
        arr = np.ascontiguousarray(self.render_array(0.5 if self.fast else 1.0))
        h, w = arr.shape[:2]
        self._img = QtGui.QImage(arr.data, w, h, 3 * w, QtGui.QImage.Format.Format_RGB888).copy()
        p = QtGui.QPainter(self)
        p.setRenderHint(QtGui.QPainter.RenderHint.SmoothPixmapTransform)
        p.drawImage(self.rect(), self._img)
        p.end()

    def snapshot(self):
        arr = np.ascontiguousarray(self.render_array(2.0))
        h, w = arr.shape[:2]
        return QtGui.QImage(arr.data, w, h, 3 * w, QtGui.QImage.Format.Format_RGB888).copy()


class SplatPanel(QtWidgets.QWidget):
    """Controls + view. set_structure(Structure) to show something."""
    atom_picked = Signal(str)
    atom_clicked = Signal(int, bool)                   # atom index (-1: empty space), add to selection

    def __init__(self, parent=None, prefer_gpu=True):
        super().__init__(parent)
        self.structure = None
        self.scene = None
        self.selection = []                            # highlighted atoms (builder)
        self.cam = splat.Camera()
        self._proj_cache = None
        lay = QtWidgets.QVBoxLayout(self); lay.setContentsMargins(0, 0, 0, 0); lay.setSpacing(2)
        # display settings live in a panel that is hidden until "display ▾" is pressed
        self.controls = QtWidgets.QWidget()
        cl = QtWidgets.QVBoxLayout(self.controls); cl.setContentsMargins(0, 0, 0, 0); cl.setSpacing(2)
        self.b_display = QtWidgets.QPushButton("display ▾"); self.b_display.setCheckable(True)
        self.b_display.setObjectName("tool"); self.b_display.setToolTip("colours, bonds, repeats, atom size, opacity")
        self.b_viewmenu = QtWidgets.QPushButton("view ▾"); self.b_viewmenu.setToolTip("standard views, save image")
        # controls
        row1 = FlowLayout()
        self.style = QtWidgets.QComboBox(); self.style.addItems(["solid", "soft (Gaussian)", "density (basis)"])
        self.style.setToolTip("solid: lit, opaque atoms and bonds (ball and stick)\n"
                              "soft: the Gaussian splats themselves, fuzzy and translucent\n"
                              "density: the free-atom electron density built from a Gaussian basis set,\n"
                              "drawn as Gaussian splats (choose the basis below)")
        self.colour = QtWidgets.QComboBox(); self.colour.addItems(["Element", "Layer"])
        self.bonds = QtWidgets.QCheckBox("Bonds"); self.bonds.setChecked(True)
        self.ortho = QtWidgets.QCheckBox("Orthographic")
        self.rep_a = QtWidgets.QSpinBox(); self.rep_b = QtWidgets.QSpinBox()
        for s in (self.rep_a, self.rep_b):
            s.setRange(1, 6); s.setValue(1)
        self.dark = QtWidgets.QCheckBox("Dark"); self.dark.setChecked(True)
        row1.addWidget(QtWidgets.QLabel("Style")); row1.addWidget(self.style)
        row1.addWidget(QtWidgets.QLabel("Colour")); row1.addWidget(self.colour); row1.addWidget(self.bonds)
        row1.addWidget(QtWidgets.QLabel("Repeat")); row1.addWidget(self.rep_a); row1.addWidget(QtWidgets.QLabel("×"))
        row1.addWidget(self.rep_b); row1.addWidget(self.ortho); row1.addWidget(self.dark); row1.addStretch(1)
        row2 = FlowLayout()
        self.size = QtWidgets.QSlider(Qt.Orientation.Horizontal); self.size.setRange(40, 180); self.size.setValue(100)
        self.edge = QtWidgets.QSlider(Qt.Orientation.Horizontal); self.edge.setRange(10, 40); self.edge.setValue(20)
        self.opac = QtWidgets.QSlider(Qt.Orientation.Horizontal); self.opac.setRange(15, 100); self.opac.setValue(100)
        for s in (self.size, self.edge, self.opac):
            s.setMaximumWidth(120)
        row2.addWidget(QtWidgets.QLabel("Size")); row2.addWidget(self.size)
        row2.addWidget(QtWidgets.QLabel("Soft ↔ sharp")); row2.addWidget(self.edge)
        row2.addWidget(QtWidgets.QLabel("Opacity")); row2.addWidget(self.opac)
        row2.addStretch(1)
        self.buttons = {}
        vm = QtWidgets.QMenu(self.b_viewmenu)
        for key, lab in (("persp", "reset view   (double-click)"), ("top", "top"), ("side_a", "side a"),
                         ("side_b", "side b")):
            vm.addAction(lab, lambda k=key: self.preset(k))
        vm.addSeparator()
        vm.addAction("toggle orthographic", lambda: self.ortho.setChecked(not self.ortho.isChecked()))
        vm.addAction("save image…", lambda: self.save_image())
        self.b_viewmenu.setMenu(vm)
        self.b_save = QtWidgets.QPushButton("save image…")
        # density from a basis set (style "density")
        self.dens_row = QtWidgets.QWidget()
        row3 = FlowLayout(self.dens_row); row3.setContentsMargins(0, 0, 0, 0)
        self.bases = {}                                # name -> basislib.Basis (loaded / downloaded)
        self.basis_box = QtWidgets.QComboBox()
        self.basis_box.setToolTip("Gaussian basis that builds each atom's orbitals and density.\n"
                                  "STO-nG are built in (Slater's rules); load or download any basis\n"
                                  "from the Basis Set Exchange (JSON), e.g. ANO-RCC-MB, cc-pVDZ, def2-SVP")
        self._fill_basis_box("STO-3G")
        self.electrons = QtWidgets.QComboBox(); self.electrons.addItems(["valence", "all electrons"])
        self.electrons.setToolTip("valence: the electrons DFTB treats explicitly (outside the noble-gas core)")
        self.kappa = QtWidgets.QSlider(Qt.Orientation.Horizontal); self.kappa.setRange(5, 100); self.kappa.setValue(25)
        self.kappa.setMaximumWidth(120); self.kappa.setToolTip("how opaque a given amount of density looks")
        self.heat = QtWidgets.QCheckBox("Heat colours")
        self.heat.setToolTip("colour each Gaussian by its peak density instead of by element")
        self.b_iso = QtWidgets.QPushButton("isosurface…")
        self.b_iso.setToolTip("ray-cast the exact density of this basis (CPU snapshot of the current view)")
        self.b_cmp = QtWidgets.QPushButton("compare bases…")
        self.b_cmp.setToolTip("radial densities 4πr²ρ(r) of every species for all available bases")
        row3.addWidget(QtWidgets.QLabel("Basis")); row3.addWidget(self.basis_box)
        row3.addWidget(self.electrons); row3.addWidget(QtWidgets.QLabel("Density")); row3.addWidget(self.kappa)
        row3.addWidget(self.heat); row3.addWidget(self.b_iso); row3.addWidget(self.b_cmp)
        self.dens_row.setVisible(False)
        cl.addLayout(row1); cl.addLayout(row2); cl.addWidget(self.dens_row)
        self.controls.setVisible(False)
        self.b_display.toggled.connect(self.controls.setVisible)
        lay.addWidget(self.controls)
        self.view_holder = QtWidgets.QVBoxLayout()
        lay.addLayout(self.view_holder, 1)
        self.status = QtWidgets.QLabel(""); self.status.setTextInteractionFlags(Qt.TextInteractionFlag.TextSelectableByMouse)
        lay.addWidget(self.status)
        self.gpu = prefer_gpu and HAVE_GL
        self.view = None
        self._make_view()
        # idle timer for the CPU view: low resolution while dragging, full after
        self.idle = QtCore.QTimer(self); self.idle.setSingleShot(True); self.idle.setInterval(160)
        self.idle.timeout.connect(self._full_res)
        for w in (self.colour, self.style):
            w.currentIndexChanged.connect(self.rebuild)
        for w in (self.bonds, ):
            w.toggled.connect(self.rebuild)
        for w in (self.rep_a, self.rep_b, self.size, self.opac):
            w.valueChanged.connect(self.rebuild)
        self.edge.valueChanged.connect(self.redraw)
        self.style.currentIndexChanged.connect(self._style_changed)
        self.edge.setEnabled(False)
        self._basis_prev = self.basis_box.currentText()
        self.basis_box.activated.connect(self._basis_chosen)
        self.electrons.currentIndexChanged.connect(self.rebuild)
        self.kappa.valueChanged.connect(self.rebuild)
        self.heat.toggled.connect(self.rebuild)
        self.b_iso.clicked.connect(self.isosurface)
        self.b_cmp.clicked.connect(self.compare_bases)
        self.dark.toggled.connect(self.redraw)
        self.ortho.toggled.connect(self._ortho)
        self.b_save.clicked.connect(self.save_image)

    # ---- view widget
    def _make_view(self):
        if self.view is not None:
            self.view_holder.removeWidget(self.view); self.view.deleteLater()
        if self.gpu:
            self.view = GLView(self)
            self.view.failed.connect(self._gpu_failed)
        else:
            self.view = CPUView(self)
        self.view.setMinimumSize(240, 200)
        self.view_holder.addWidget(self.view, 1)
        self.renderer_name = "GPU (OpenGL)" if self.gpu else "CPU (numpy)"

    def _gpu_failed(self, msg):
        self.gpu = False
        self._make_view()
        self.status.setText(f"OpenGL unavailable ({msg.splitlines()[0][:80]}); using the CPU renderer")

    # ---- state
    def background(self):
        return tuple(theme.VIEW) if self.dark.isChecked() else (1.0, 1.0, 1.0)

    def hardness(self):
        return 1.0 if self.density() else self.edge.value() / 10.0

    def solid(self):
        return self.style.currentIndex() == 0

    def density(self):
        return self.style.currentIndex() == 2

    def _style_changed(self, i):
        self.edge.setEnabled(i == 1)
        self.dens_row.setVisible(i == 2)
        if i == 2 and not self.b_display.isChecked():
            self.b_display.setChecked(True)            # show where the basis is chosen

    # ---- basis sets
    BUILTIN = ["STO-1G", "STO-2G", "STO-3G", "STO-4G", "STO-5G", "STO-6G"]
    LOAD, FETCH = "load BSE file…", "download from BSE…"

    def _fill_basis_box(self, current):
        b = self.basis_box
        b.blockSignals(True); b.clear()
        b.addItems(self.BUILTIN)
        if self.bases:
            b.insertSeparator(b.count()); b.addItems(list(self.bases))
        b.insertSeparator(b.count()); b.addItems([self.LOAD, self.FETCH])
        i = b.findText(current)
        b.setCurrentIndex(i if i >= 0 else 2)
        b.blockSignals(False)

    def _basis_chosen(self, *_):
        t = self.basis_box.currentText()
        if t == self.LOAD:
            fn, _ = QtWidgets.QFileDialog.getOpenFileName(self, "Basis set (Basis Set Exchange JSON)", "",
                                                          "BSE JSON (*.json);;All files (*)")
            name = None
            if fn:
                try:
                    b = basislib.BSEBasis.load(fn)
                    self.bases[b.name] = b; name = b.name
                except Exception as exc:
                    self.status.setText(f"could not read {fn}: {exc}")
            self._fill_basis_box(name or self._basis_prev)
        elif t == self.FETCH:
            name = self._fetch()
            self._fill_basis_box(name or self._basis_prev)
        self._basis_prev = self.basis_box.currentText()
        self.rebuild()

    def _fetch(self):
        st = self.structure
        els = st.species() if st is not None and st.natoms else ["H"]
        name, ok = QtWidgets.QInputDialog.getText(
            self, "Basis Set Exchange", f"basis name for {' '.join(els)}\n(e.g. ANO-RCC-MB, cc-pVDZ, def2-SVP, 6-31G*)",
            text="ANO-RCC-MB")
        if not ok or not name.strip():
            return None
        QtWidgets.QApplication.setOverrideCursor(Qt.CursorShape.WaitCursor)
        try:
            b = basislib.fetch_bse(name.strip(), els)
        except Exception as exc:
            self.status.setText(f"download failed ({exc}); you can save the JSON from basissetexchange.org "
                                f"and use [ load BSE file… ]")
            return None
        finally:
            QtWidgets.QApplication.restoreOverrideCursor()
        self.bases[b.name] = b
        missing = [e for e in els if not b.has(e)]
        if missing:
            self.status.setText(f"{b.name} has no {' '.join(missing)}: STO-3G is used for those")
        return b.name

    def current_basis(self):
        t = self.basis_box.currentText()
        return self.bases.get(t) or basislib.builtin(t) or basislib.STOnG(3)

    def _resolve(self, sym):
        return basislib.STOnG(3)

    def which(self):
        return "valence" if self.electrons.currentIndex() == 0 else "all"

    def set_structure(self, st, keep_view=False):
        self.structure = st
        if st is not None and st.lattice is not None:
            big = st.natoms > 400
            self.rep_a.blockSignals(True); self.rep_b.blockSignals(True)
            self.rep_a.setValue(1 if big else 3); self.rep_b.setValue(1 if big else 3)
            self.rep_a.blockSignals(False); self.rep_b.blockSignals(False)
        self.rebuild(reset=not keep_view)

    def rebuild(self, *_, reset=False):
        st = self.structure
        if st is None or st.natoms == 0:
            self.scene = None
            self.status.setText("empty — pick an element, choose [ add atom ] and click here")
        elif self.density():
            b = self.current_basis()
            try:
                self.scene, notes = basislib.density_scene(st, b, self.which(), kappa=self.kappa.value() / 10,
                                                           colour="heat" if self.heat.isChecked() else "element",
                                                           repeat=(self.rep_a.value(), self.rep_b.value()),
                                                           resolve=self._resolve)
            except Exception as exc:                   # e.g. a basis file without these elements
                self.scene, notes = basislib.density_scene(st, basislib.STOnG(3), self.which(),
                                                           repeat=(self.rep_a.value(), self.rep_b.value()))
                notes = {"!": f"{exc}; showing STO-3G"}
            sel = [i for i in self.selection if 0 <= i < st.natoms]
            if sel:
                m = np.isin(self.scene.atom, sel)
                self.scene.rgb[m] = 0.4 * self.scene.rgb[m] + 0.6 * np.array([0.95, 0.76, 0.30])
            if reset or not getattr(self, "_fitted", False):
                self.cam.fit(*self.scene.bounds()); self._fitted = True
            txt = " · ".join(f"{k} {v}" if k != "!" else v for k, v in notes.items())
            self.status.setText(f"{b.name} {self.which()} density · {txt} · {self.scene.n} Gaussians")
        else:
            self.scene = splat.build_scene(st, atom_scale=self.size.value() / 100, show_bonds=self.bonds.isChecked(),
                                           repeat=(self.rep_a.value(), self.rep_b.value()),
                                           colour_by="layer" if self.colour.currentIndex() == 1 else "element",
                                           opacity=self.opac.value() / 100, solid=self.solid())
            sel = [i for i in self.selection if 0 <= i < st.natoms]
            if sel:                                    # selected atoms: gold, slightly larger
                m = np.isin(self.scene.atom, sel)
                gold = np.array([0.95, 0.76, 0.30])
                self.scene.rgb[m] = 0.25 * self.scene.rgb[m] + 0.75 * gold
                self.scene.cov[m] *= 1.35
            if reset or not getattr(self, "_fitted", False):
                self.cam.fit(*self.scene.bounds()); self._fitted = True
            self.status.setText(f"{st.natoms} atoms · {self.scene.n} Gaussians · {self.renderer_name}")
        self.redraw()

    def projection(self, w, h):
        if self.scene is None:
            return None
        P = splat.project(self.scene, self.cam, w, h)
        self._proj_cache = (P, w, h)
        return P

    def redraw(self, *_):
        if self.view is not None:
            self.view.update()

    def interacting(self, on):
        if isinstance(self.view, CPUView):
            self.view.fast = on or self.idle.isActive()
            if not on:
                self.idle.start()
        self.redraw()

    def _full_res(self):
        if isinstance(self.view, CPUView):
            self.view.fast = False
            self.redraw()

    def preset(self, key):
        self.cam.preset(key)
        if key == "persp" and self.scene is not None:
            self.cam.fit(*self.scene.bounds())
        self.redraw()

    def reset_view(self):
        self.preset("persp")

    def _ortho(self, on):
        self.cam.ortho = on
        self.redraw()

    def set_selection(self, sel):
        self.selection = list(sel)
        self.rebuild()

    def picked(self, px, py, add=False):
        if self._proj_cache is None or self.structure is None:
            self.atom_clicked.emit(-1, add)
            return
        i = splat.pick(self._proj_cache[0], px, py, nearest=self.density())
        self.atom_clicked.emit(-1 if i is None else int(i), add)
        if i is None:
            return
        st = self.structure
        lay = st.layers()[i] + 1
        x, y, z = st.xyz[i]
        msg = f"atom {i + 1}: {st.symbols[i]}  ({x:.3f}, {y:.3f}, {z:.3f}) Å  · layer {lay}"
        self.status.setText(msg)
        self.atom_picked.emit(msg)

    def save_image(self):
        fn, _ = QtWidgets.QFileDialog.getSaveFileName(self, "Save structure image", "structure.png", "PNG (*.png)")
        if fn:
            self.view.snapshot().save(fn)


class IsoDialog(QtWidgets.QDialog):
    """CPU ray-cast isosurfaces of the basis density for the current view."""

    def __init__(self, panel):
        super().__init__(panel)
        self.panel = panel
        self.setWindowTitle("density isosurfaces")
        lay = QtWidgets.QVBoxLayout(self)
        row = FlowLayout()
        self.outer = QtWidgets.QDoubleSpinBox(); self.outer.setDecimals(4); self.outer.setRange(1e-4, 1.0)
        self.outer.setSingleStep(0.001); self.outer.setValue(0.004)
        self.inner = QtWidgets.QDoubleSpinBox(); self.inner.setDecimals(4); self.inner.setRange(1e-4, 5.0)
        self.inner.setSingleStep(0.01); self.inner.setValue(0.06)
        self.b_go = QtWidgets.QPushButton("render"); self.b_save = QtWidgets.QPushButton("save image…")
        row.addWidget(QtWidgets.QLabel("outer (e/bohr³)")); row.addWidget(self.outer)
        row.addWidget(QtWidgets.QLabel("inner")); row.addWidget(self.inner)
        row.addWidget(self.b_go); row.addWidget(self.b_save)
        lay.addLayout(row)
        self.label = QtWidgets.QLabel(); self.label.setAlignment(Qt.AlignmentFlag.AlignCenter)
        lay.addWidget(self.label, 1)
        self.info = QtWidgets.QLabel(""); self.info.setObjectName("dim")
        lay.addWidget(self.info)
        self.img = None
        self.b_go.clicked.connect(self.render)
        self.b_save.clicked.connect(self.save)

    def render(self):
        p = self.panel
        st = p.structure
        if st is None or st.natoms == 0:
            return
        w = int(max(min(p.view.width(), 900), 200)); h = int(max(min(p.view.height(), 700), 160))
        QtWidgets.QApplication.setOverrideCursor(Qt.CursorShape.WaitCursor)
        try:
            b = p.current_basis()
            arr = basislib.isosurface_image(st, b, p.cam, w, h, p.which(),
                                            levels=((self.outer.value(), 0.33), (self.inner.value(), 1.0)),
                                            bg=p.background(), resolve=p._resolve)
        finally:
            QtWidgets.QApplication.restoreOverrideCursor()
        arr = np.ascontiguousarray(arr)
        self.img = QtGui.QImage(arr.data, w, h, 3 * w, QtGui.QImage.Format.Format_RGB888).copy()
        self.label.setPixmap(QtGui.QPixmap.fromImage(self.img))
        self.info.setText(f"{b.name} · {p.which()} · outer {self.outer.value():g} (translucent), inner "
                          f"{self.inner.value():g} e/bohr³ · orthographic, coloured by the dominant atom")

    def save(self):
        if self.img is None:
            return
        fn, _ = QtWidgets.QFileDialog.getSaveFileName(self, "Save isosurface image", "density_iso.png", "PNG (*.png)")
        if fn:
            self.img.save(fn)


def compare_figure(fig, species, bases, which="valence"):
    """4 pi r^2 rho(r) per species, one curve per basis (journal style)."""
    fig.clear()
    sp = list(species)[:6]
    n = len(sp)
    cols = min(n, 3); rows = (n + cols - 1) // cols
    for k, s_ in enumerate(sp):
        ax = fig.add_subplot(rows, cols, k + 1)
        for b in bases:
            if isinstance(b, basislib.BSEBasis) and not b.has(s_):
                continue
            try:
                r, y = basislib.radial_profile(s_, b, which)
            except Exception:
                continue
            ax.plot(r, y, lw=1.2, label=b.name)
        ax.set_xlim(0, 4.0 if s_ not in ("H", "He") else 2.5)
        ax.set_title(f"{s_}  ({which})", fontsize=9)
        ax.set_xlabel("r (Å)")
        if k % cols == 0:
            ax.set_ylabel("4πr²ρ (e/bohr)")
    handles = {}
    for ax in fig.axes:
        for h_ in ax.get_lines():
            handles.setdefault(h_.get_label(), h_)
    try:
        fig.legend(list(handles.values()), list(handles), loc="outside right upper", fontsize=8, frameon=False)
    except Exception:                                  # matplotlib < 3.7
        fig.axes[0].legend(fontsize=7, frameon=False)
    return fig


def _compare_bases(self):
    st = self.structure
    if st is None or st.natoms == 0:
        return
    from . import app as _app                          # late: app imports this module
    bases = [basislib.STOnG(n) for n in (1, 2, 3, 6)] + list(self.bases.values())
    cur = self.current_basis()
    if cur.name not in [b.name for b in bases]:
        bases.append(cur)
    dlg = QtWidgets.QDialog(self); dlg.setWindowTitle("radial densities by basis")
    lay = QtWidgets.QVBoxLayout(dlg)
    import matplotlib
    with matplotlib.rc_context(theme.journal_rc()):
        canvas = _app.Canvas(dlg, 8, 4.5)
        compare_figure(canvas.fig, st.species(), bases, self.which())
    lay.addWidget(_app.plot_box(dlg, canvas), 1)
    dlg.resize(900, 520)
    canvas.draw_idle()
    dlg.show()
    self._cmp_dialog = dlg


def _isosurface(self):
    if self.structure is None or self.structure.natoms == 0:
        return
    dlg = IsoDialog(self)
    dlg.resize(min(self.view.width(), 900) + 40, min(self.view.height(), 700) + 110)
    dlg.show()
    dlg.render()
    self._iso_dialog = dlg


SplatPanel.compare_bases = _compare_bases
SplatPanel.isosurface = _isosurface
