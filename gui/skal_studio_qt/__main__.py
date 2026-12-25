"""python -m skal_studio_qt [project folder] [--no-splash]"""
import sys

from skal_studio_qt.app_qt import QtWidgets
from skal_studio_qt import splash as S

splash = None
if S.wanted(sys.argv):
    from skal_studio_qt.splat_view import set_default_gl_format   # before the QApplication exists
    set_default_gl_format()
    app = QtWidgets.QApplication(sys.argv)
    splash = S.AsciiSplash("0.5.6")
    splash.show()
    splash.message("loading numpy, matplotlib, OpenGL …")
else:
    app = None
from skal_studio_qt.app import main   # heavy imports happen here, while the splash is on screen

main(app, splash)
