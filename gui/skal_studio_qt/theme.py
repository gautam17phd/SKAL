"""SKAL Studio look: a dark, terminal-style interface (fixed-width font, parchment ink, gold accents, the
ASCII horn in the header) with plots drawn on light "journal" pages (serif fonts, ticks inside, thin
frames), ready to go into a paper.

apply(app) sets the palette, font and style sheet; journal_rc() returns the matplotlib settings;
Header() is the ASCII strip at the top of the main window; bracket_buttons(widget) writes buttons as
[ run ]."""
import os

from .app_qt import QtCore, QtGui, QtWidgets

HERE = os.path.dirname(os.path.abspath(__file__))

# colour themes. glass needs a translucent window (set at start-up; see main()); phosphor is a green terminal
THEMES = {
    # default pair: sunset (dark) and daylight (light); the logo is a gradient, the interface one accent colour
    "sunset": dict(BG="#1b1c22", WIN="#1b1c22", PANEL="#22232b", LINE="#3a3b48", INK="#e9e6df", DIM="#8d8b99",
                   GOLD="#ff9f1a", GOLD_D="#8a5410", ACC_INK="#1b1c22", HANDLE="#3a3b48", VIEW=(0.085, 0.09, 0.11),
                   A2="#4fd6ff", WARN="#ffd21a", ERR="#ff5a5a",
                   LOGO=["#ff4d1a", "#ff9f1a", "#ffe11a", "#9dff1a"], SHADOW="#6b3a10",
                   HORN=["#ff6a2a", "#ffd21a", "#8cff3a"], LIGHT=False),
    "daylight": dict(BG="#f5f1e8", WIN="#f5f1e8", PANEL="#fffcf5", LINE="#dcd3c2", INK="#24201a", DIM="#8a8173",
                     GOLD="#d0661a", GOLD_D="#e8b98a", ACC_INK="#fffcf5", HANDLE="#d3c8b3", VIEW=(0.97, 0.955, 0.93),
                     A2="#1f7fb0", WARN="#b88a00", ERR="#c83a2a",
                     LOGO=["#e8401a", "#f08a10", "#e6b800", "#5aa800"], SHADOW="#e8d8b8",
                     HORN=["#e8501a", "#e0a000", "#5a9a10"], LIGHT=True),
    "dark": dict(BG="#0d0f12", WIN="#0d0f12", PANEL="#13161b", LINE="#2c323a", INK="#e4d9c2", DIM="#8a8f98",
                 GOLD="#d9b45a", GOLD_D="#8a6d2c", ACC_INK="#0d0f12", HANDLE="#2f353d", VIEW=(0.05, 0.06, 0.07)),
    "glass": dict(BG="transparent", WIN="rgba(16, 19, 25, 0.66)", PANEL="rgba(255, 255, 255, 0.07)",
                  LINE="rgba(255, 255, 255, 0.16)", INK="#f2eee6", DIM="#b2b7c0", GOLD="#f0c96a",
                  GOLD_D="rgba(240, 201, 106, 0.55)", ACC_INK="#1a1406", HANDLE="rgba(255, 255, 255, 0.22)",
                  VIEW=(0.07, 0.08, 0.10)),
    "phosphor": dict(BG="#050a06", WIN="#050a06", PANEL="#08110a", LINE="#1d4a26", INK="#7dff9a", DIM="#3fa45a",
                     GOLD="#7dff9a", GOLD_D="#2f7a42", ACC_INK="#031006", HANDLE="#1d4a26", VIEW=(0.01, 0.03, 0.015)),
    "amber": dict(BG="#0b0700", WIN="#0b0700", PANEL="#120c02", LINE="#4a3410", INK="#ffb000", DIM="#a86f00",
                  GOLD="#ffcf5a", GOLD_D="#7a5410", ACC_INK="#120c00", HANDLE="#4a3410", VIEW=(0.04, 0.025, 0.0)),
}
PAIR = {"sunset": "daylight", "daylight": "sunset"}   # dark <-> light switch
DEFAULT = "sunset"
NAME = DEFAULT
BG = WIN = PANEL = LINE = INK = DIM = GOLD = GOLD_D = ACC_INK = HANDLE = A2 = WARN = ERR = SHADOW = ""
LOGO = HORN = []
LIGHT = False
VIEW = (0.05, 0.06, 0.07)
PAPER = "#fbf8f1"     # journal pages behind the plots (all themes)


def set_colours(name):
    global NAME, BG, WIN, PANEL, LINE, INK, DIM, GOLD, GOLD_D, ACC_INK, HANDLE, VIEW, A2, WARN, ERR, LOGO, HORN
    global SHADOW, LIGHT
    NAME = name if name in THEMES else DEFAULT
    t = THEMES[NAME]
    BG, WIN, PANEL, LINE, INK, DIM = t["BG"], t["WIN"], t["PANEL"], t["LINE"], t["INK"], t["DIM"]
    GOLD, GOLD_D, ACC_INK, HANDLE, VIEW = t["GOLD"], t["GOLD_D"], t["ACC_INK"], t["HANDLE"], t["VIEW"]
    A2, WARN, ERR = t.get("A2", GOLD), t.get("WARN", GOLD), t.get("ERR", "#ff5a5a")
    LOGO, HORN = t.get("LOGO", [GOLD, GOLD]), t.get("HORN", [INK, INK])     # single-colour themes: flat logo
    SHADOW, LIGHT = t.get("SHADOW", GOLD_D), t.get("LIGHT", False)


set_colours(DEFAULT)


def fixed_font(size=None):
    f = QtGui.QFontDatabase.systemFont(QtGui.QFontDatabase.SystemFont.FixedFont)
    if size:
        f.setPointSizeF(size)
    return f


def style_sheet(family):
    return f"""
* {{ font-family: '{family}'; }}
QWidget {{ background: {BG}; color: {INK}; selection-background-color: {GOLD}; selection-color: {ACC_INK}; }}
QMainWindow, QDialog, QMessageBox {{ background: {WIN}; }}
QMenuBar {{ background: {WIN}; color: {INK}; }}
QMenuBar::item:selected {{ background: {GOLD}; color: {ACC_INK}; }}
QMainWindow::separator {{ background: {LINE}; width: 1px; height: 1px; }}
QToolTip {{ background: {PANEL}; color: {INK}; border: 1px solid {GOLD_D}; }}
QLabel {{ background: transparent; }}
QGroupBox {{ border: 1px solid {LINE}; margin-top: 14px; padding: 10px 8px 8px 8px; }}
QGroupBox::title {{ subcontrol-origin: margin; left: 10px; padding: 0 4px; color: {GOLD}; }}
QDockWidget {{ color: {GOLD}; titlebar-close-icon: none; }}
QDockWidget::title {{ background: {WIN}; padding: 6px 8px; border-bottom: 1px solid {LINE}; }}
QTabWidget::pane {{ border: 1px solid {LINE}; top: -1px; }}
QTabBar::tab {{ background: {BG}; color: {DIM}; padding: 5px 14px; margin-right: 2px; border: none; }}
QTabBar::tab:hover {{ color: {INK}; }}
QTabBar::tab:selected {{ background: {GOLD}; color: {ACC_INK}; font-weight: bold; }}
QPushButton {{ background: {PANEL}; color: {INK}; border: 1px solid {LINE}; padding: 3px 8px; }}
QPushButton:hover {{ border-color: {GOLD}; color: {GOLD}; }}
QPushButton:pressed, QPushButton:checked {{ background: {GOLD}; color: {ACC_INK}; }}
QPushButton:disabled {{ color: {DIM}; border-color: {PANEL}; }}
QPushButton:default {{ border-color: {GOLD_D}; }}
QLineEdit, QPlainTextEdit, QTextEdit, QSpinBox, QDoubleSpinBox, QComboBox, QListWidget, QTreeWidget,
QTableWidget, QTableView, QListView {{
    background: {PANEL}; color: {INK}; border: 1px solid {LINE}; padding: 2px 4px; }}
QLineEdit:focus, QPlainTextEdit:focus, QSpinBox:focus, QDoubleSpinBox:focus, QComboBox:focus {{
    border-color: {GOLD_D}; }}
QComboBox::drop-down {{ border: none; width: 16px; }}
QComboBox QAbstractItemView {{ background: {PANEL}; border: 1px solid {GOLD_D}; }}
QHeaderView::section {{ background: {WIN}; color: {GOLD}; border: none; border-bottom: 1px solid {LINE};
    padding: 3px 6px; }}
QTableWidget, QTableView {{ gridline-color: {LINE}; }}
QCheckBox::indicator, QRadioButton::indicator {{ width: 12px; height: 12px; border: 1px solid {DIM};
    background: {PANEL}; }}
QCheckBox::indicator:checked, QRadioButton::indicator:checked {{ background: {GOLD}; border-color: {GOLD}; }}
QProgressBar {{ border: 1px solid {LINE}; background: {PANEL}; color: {INK}; text-align: center; height: 14px; }}
QProgressBar::chunk {{ background: {GOLD}; }}
QScrollBar:vertical, QScrollBar:horizontal {{ background: transparent; border: none; width: 10px; height: 10px; }}
QScrollBar::handle {{ background: {HANDLE}; min-height: 20px; min-width: 20px; }}
QScrollBar::handle:hover {{ background: {GOLD_D}; }}
QScrollBar::add-line, QScrollBar::sub-line {{ width: 0; height: 0; }}
QStatusBar {{ background: {WIN}; color: {DIM}; border-top: 1px solid {LINE}; }}
QMenu {{ background: {PANEL}; border: 1px solid {LINE}; }}
QMenu::item:selected {{ background: {GOLD}; color: {ACC_INK}; }}
QSplitter::handle {{ background: {LINE}; }}
QSplitter::handle:hover {{ background: {GOLD}; }}
QFrame#journal {{ background: {PAPER}; border: 1px solid {LINE}; }}
QFrame#journal QWidget {{ background: {PAPER}; color: #1c1a16; }}
QFrame#journal QToolButton {{ background: {PAPER}; border: none; padding: 2px; }}
QFrame#journal QToolButton:hover {{ background: #ece4d2; }}
QFrame#journal QLabel {{ color: #6b655a; }}
QLabel#brandword {{ color: {GOLD}; }}
QLabel#brandhorn {{ color: {INK}; }}
QLabel#dim {{ color: {DIM}; }}
QLabel#acc {{ color: {GOLD}; }}
QPushButton#tool:checked {{ background: {GOLD}; color: {ACC_INK}; border-color: {GOLD}; }}
QPushButton#element {{ padding: 2px 4px; min-width: 26px; }}
QPushButton#element:checked {{ background: {GOLD}; color: {ACC_INK}; border-color: {GOLD}; }}
"""


def apply(app, name=None):
    if name:
        set_colours(name)
    family = fixed_font().family()
    app.setStyle("Fusion")
    pal = QtGui.QPalette()
    C = QtGui.QColor
    R = QtGui.QPalette.ColorRole
    solid = lambda c: THEMES["dark"]["PANEL"] if (c.startswith("rgba") or c == "transparent") else c
    for role, col in ((R.Window, solid(WIN)), (R.WindowText, INK), (R.Base, solid(PANEL)),
                      (R.AlternateBase, solid(PANEL)), (R.Text, INK), (R.Button, solid(PANEL)),
                      (R.ButtonText, INK), (R.Highlight, GOLD), (R.HighlightedText, ACC_INK),
                      (R.ToolTipBase, solid(PANEL)), (R.ToolTipText, INK), (R.PlaceholderText, DIM), (R.Link, GOLD)):
        pal.setColor(role, C(col))
    app.setPalette(pal)
    f = fixed_font(); f.setPointSizeF(11)
    app.setFont(f)
    app.setStyleSheet(style_sheet(family))


def journal_rc():
    """matplotlib settings for the plots: journal figure style on paper"""
    return {"font.family": "serif", "font.serif": ["STIX Two Text", "STIXGeneral", "Times New Roman", "DejaVu Serif"],
            "mathtext.fontset": "stix", "font.size": 10.5, "axes.titlesize": 10.5, "axes.labelsize": 11,
            "axes.linewidth": 0.8, "axes.edgecolor": "#1c1a16", "axes.labelcolor": "#1c1a16",
            "axes.facecolor": PAPER, "figure.facecolor": PAPER, "savefig.facecolor": "white",
            "xtick.direction": "in", "ytick.direction": "in", "xtick.top": True, "ytick.right": True,
            "xtick.major.size": 4, "ytick.major.size": 4, "xtick.minor.size": 2, "ytick.minor.size": 2,
            "xtick.color": "#1c1a16", "ytick.color": "#1c1a16", "text.color": "#1c1a16",
            "legend.frameon": False, "lines.linewidth": 1.2, "savefig.dpi": 300, "savefig.bbox": "tight"}


def journal_frame(parent, inner):
    """put a plot (canvas + toolbar) on a light journal page inside the dark interface"""
    fr = QtWidgets.QFrame(parent); fr.setObjectName("journal")
    lay = QtWidgets.QVBoxLayout(fr); lay.setContentsMargins(10, 8, 10, 10)
    lay.addWidget(inner, 1)
    return fr


def bracket_buttons(root):
    """terminal-style buttons: [ open project ]"""
    for b in root.findChildren(QtWidgets.QPushButton):
        if b.objectName() == "element":                # element symbols keep their case and no brackets
            continue
        t = b.text()
        if t and not t.startswith("["):
            b.setText(f"[ {t[0].lower() + t[1:] if not t[:2].isupper() else t} ]")


BLOCK = ["                     ▄▀▀▄",
         "                     ▀▄▄▀",
         "███████╗ ██╗  ██╗   █████╗   ██╗",
         "██╔════╝ ██║ ██╔╝  ██╔══██╗  ██║",
         "███████╗ █████╔╝   ███████║  ██║",
         "╚════██║ ██╔═██╗   ██╔══██║  ██║",
         "███████║ ██║  ██╗  ██║  ██║  ███████╗",
         "╚══════╝ ╚═╝  ╚═╝  ╚═╝  ╚═╝  ╚══════╝"]


def _hex(c):
    c = c.lstrip("#"); return [int(c[i:i + 2], 16) for i in (0, 2, 4)]


def gradient(stops, t):
    """colour at t in [0, 1] along a list of hex stops"""
    t = min(max(t, 0.0), 1.0); n = len(stops) - 1
    if n <= 0:
        return stops[0]
    k = min(int(t * n), n - 1); f = t * n - k
    a, b = _hex(stops[k]), _hex(stops[k + 1])
    return "#%02x%02x%02x" % tuple(int(round(x * (1 - f) + y * f)) for x, y in zip(a, b))


def gradient_html(lines, stops, size, shadow=None, shadow_chars="╔╗╚╝═║", tilt=0.25):
    """ASCII art as rich text, every character coloured along a left-to-right (slightly diagonal) gradient;
    the box-drawing 'shadow' characters of the block letters in one darker colour"""
    esc = {"&": "&amp;", "<": "&lt;", ">": "&gt;"}
    W = max(len(l) for l in lines) or 1; H = len(lines) or 1
    rows = []
    for r, line in enumerate(lines):
        out, cur, buf = [], None, ""
        for c, ch in enumerate(line):
            col = None if ch == " " else (shadow if shadow and ch in shadow_chars else
                                          gradient(stops, (c / W) * (1 - tilt) + tilt * r / H))
            if col != cur:
                if buf:
                    out.append(buf if cur is None else f'<span style="color:{cur}">{buf}</span>')
                cur, buf = col, ""
            buf += esc.get(ch, ch)
        if buf:
            out.append(buf if cur is None else f'<span style="color:{cur}">{buf}</span>')
        rows.append("".join(out))
    fam = fixed_font().family()
    return (f'<pre style="margin:0; font-family:\'{fam}\'; font-size:{size}pt">' + "<br>".join(rows) + "</pre>")


class SideBrand(QtWidgets.QWidget):
    """Left-panel logo: ASCII horn, the block-letter SKÅL under it (both in the theme's gradient), and the
    library name. refresh() after a theme change."""
    def __init__(self, version="", parent=None):
        super().__init__(parent)
        try:
            self.horn = open(os.path.join(HERE, "sidebar.txt"), encoding="utf-8").read().rstrip("\n").split("\n")
        except OSError:
            self.horn = []
        lay = QtWidgets.QVBoxLayout(self); lay.setContentsMargins(4, 6, 4, 4); lay.setSpacing(6)
        self.l_horn = QtWidgets.QLabel(); self.l_word = QtWidgets.QLabel()
        for l in (self.l_horn, self.l_word):
            l.setTextFormat(QtCore.Qt.TextFormat.RichText)
        if self.horn:
            lay.addWidget(self.l_horn)
        lay.addWidget(self.l_word)
        sub = QtWidgets.QLabel(f"slater–koster atomistic library\nskal studio {version}")
        sub.setObjectName("dim"); sub.setFont(fixed_font(9.5))
        lay.addWidget(sub)
        self.refresh()

    def refresh(self):
        if self.horn:
            self.l_horn.setText(gradient_html(self.horn, HORN, 6.0, tilt=0.1))
        self.l_word.setText(gradient_html(BLOCK, LOGO, 7.0, shadow=SHADOW))


class FlowLayout(QtWidgets.QLayout):
    """Lays widgets out left to right and wraps them onto the next line when the window is narrow
    (Qt's flow-layout example). addStretch() is accepted and ignored."""
    def __init__(self, parent=None, spacing=4):
        super().__init__(parent)
        self._items = []
        self._sp = spacing
        self.setContentsMargins(0, 0, 0, 0)

    def addItem(self, item):
        self._items.append(item)

    def addStretch(self, *a):
        pass

    def addSpacing(self, *a):
        pass

    def count(self):
        return len(self._items)

    def itemAt(self, i):
        return self._items[i] if 0 <= i < len(self._items) else None

    def takeAt(self, i):
        return self._items.pop(i) if 0 <= i < len(self._items) else None

    def expandingDirections(self):
        return QtCore.Qt.Orientation(0)

    def hasHeightForWidth(self):
        return True

    def heightForWidth(self, w):
        return self._do(QtCore.QRect(0, 0, w, 0), True)

    def setGeometry(self, rect):
        super().setGeometry(rect)
        self._do(rect, False)

    def sizeHint(self):
        return self.minimumSize()

    def minimumSize(self):
        s = QtCore.QSize()
        for it in self._items:
            s = s.expandedTo(it.minimumSize())
        m = self.contentsMargins()
        return s + QtCore.QSize(m.left() + m.right(), m.top() + m.bottom())

    def _do(self, rect, test):
        m = self.contentsMargins()
        r = rect.adjusted(m.left(), m.top(), -m.right(), -m.bottom())
        x, y, line = r.x(), r.y(), 0
        for it in self._items:
            if it.widget() is not None and it.widget().isHidden():
                continue
            hint = it.sizeHint()
            nx = x + hint.width() + self._sp
            if nx - self._sp > r.right() + 1 and line > 0:
                x, y = r.x(), y + line + self._sp
                nx, line = x + hint.width() + self._sp, 0
            if not test:
                it.setGeometry(QtCore.QRect(QtCore.QPoint(x, y), hint))
            x = nx
            line = max(line, hint.height())
        return y + line - rect.y() + m.bottom()


def scrolled(widget, horizontal=False):
    """wrap a page in a scroll area, so that it still works when the window is smaller than its contents"""
    sa = QtWidgets.QScrollArea()
    sa.setWidgetResizable(True)
    sa.setFrameShape(QtWidgets.QFrame.Shape.NoFrame)
    if not horizontal:
        sa.setHorizontalScrollBarPolicy(QtCore.Qt.ScrollBarPolicy.ScrollBarAlwaysOff)
    sa.setWidget(widget)
    return sa
