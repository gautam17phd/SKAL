"""ASCII splash screen shown while SKAL Studio starts (before matplotlib, numpy and OpenGL are imported).

The art (splash.txt) is generated from the logo by tools/make_ascii_logo.py. SKAL_NO_SPLASH=1 or
--no-splash skips it; a click closes it early."""
import os
import time

from .app_qt import QtCore, QtGui, QtWidgets
from . import theme

HERE = os.path.dirname(os.path.abspath(__file__))


class AsciiSplash(QtWidgets.QWidget):
    def __init__(self, version=""):
        flags = QtCore.Qt.WindowType.SplashScreen | QtCore.Qt.WindowType.FramelessWindowHint | \
                QtCore.Qt.WindowType.WindowStaysOnTopHint
        super().__init__(None, flags)
        self.t0 = time.time()
        theme.set_colours(QtCore.QSettings("SKAL", "SKAL Studio").value("theme2", theme.DEFAULT))
        BG, MUTE = theme.WIN if not theme.WIN.startswith("rgba") else "#101319", theme.DIM
        try:
            art = open(os.path.join(HERE, "splash.txt"), encoding="utf-8").read().rstrip("\n").split("\n")
        except OSError:
            art = ["S K A L"]
        ncol = max(len(l) for l in art)
        # the title block (big letters) is everything after the first empty line
        cut = art.index("") if "" in art else len(art)
        horn, rest = art[:cut], art[cut:]
        screen = QtGui.QGuiApplication.primaryScreen().availableGeometry()
        font = QtGui.QFontDatabase.systemFont(QtGui.QFontDatabase.SystemFont.FixedFont)
        target = 0.78 * screen.width()                       # fit the art to ~78% of the screen width
        size = 12.0
        for _ in range(30):
            font.setPointSizeF(size)
            if QtGui.QFontMetricsF(font).horizontalAdvance("M" * ncol) <= target:
                break
            size *= 0.92
        font.setPointSizeF(max(size, 3.5))
        esc = lambda s: s.replace("&", "&amp;").replace("<", "&lt;").replace(">", "&gt;")
        sz = round(float(font.pointSizeF()), 2)
        title = [l for l in rest[:-1]]
        html = (theme.gradient_html(horn, theme.HORN, sz, tilt=0.1) +
                theme.gradient_html(title, theme.LOGO, sz, tilt=0.15) +
                f'<pre style="margin:0; font-family:\'{font.family()}\'; font-size:{sz}pt; color:{MUTE}">'
                f'{esc(rest[-1] if rest else "")}</pre>')
        self.art = QtWidgets.QLabel(); self.art.setFont(font); self.art.setTextFormat(QtCore.Qt.TextFormat.RichText)
        self.art.setText(html)
        small = QtGui.QFont(font); small.setPointSizeF(11)    # the system fixed font (Menlo on macOS)
        self.status = QtWidgets.QLabel("starting …"); self.status.setFont(small)
        self.status.setStyleSheet(f"color:{MUTE}")
        ver = QtWidgets.QLabel(f"SKAL Studio {version}".strip()); ver.setFont(small)
        ver.setStyleSheet(f"color:{MUTE}")
        lay = QtWidgets.QVBoxLayout(self)
        lay.setContentsMargins(40, 36, 40, 22)
        lay.addWidget(self.art, 0, QtCore.Qt.AlignmentFlag.AlignHCenter)
        row = QtWidgets.QHBoxLayout(); row.addWidget(self.status); row.addStretch(1); row.addWidget(ver)
        lay.addSpacing(10); lay.addLayout(row)
        self.setStyleSheet(f"background:{BG}")
        self.adjustSize()
        self.move(screen.center() - self.rect().center())

    def show(self):
        super().show(); self.raise_()
        # macOS draws a new window only after a few turns of the event loop; do them now, before the
        # slow imports block it
        end = time.time() + 0.25
        while time.time() < end:
            QtWidgets.QApplication.processEvents(QtCore.QEventLoop.ProcessEventsFlag.AllEvents, 20)
            self.repaint()
            time.sleep(0.01)
        self.t0 = time.time()

    def message(self, text):
        self.status.setText(text)
        self.status.repaint()
        QtWidgets.QApplication.processEvents()

    def mousePressEvent(self, e):
        self.close()

    def finish(self, window, min_seconds=2.5, after_ready=0.8):
        """Close after at least min_seconds on screen (and after_ready once loading is done), then raise
        the main window."""
        left = max(after_ready, min_seconds - (time.time() - self.t0))
        def done():
            self.close(); window.show(); window.raise_(); window.activateWindow()
        QtCore.QTimer.singleShot(int(1000 * left), done)


def wanted(argv):
    return os.environ.get("SKAL_NO_SPLASH", "0") in ("", "0") and "--no-splash" not in argv
