"""Qt binding used by SKAL Studio: PySide6, or PyQt6 as a fallback."""
try:
    from PySide6 import QtCore, QtGui, QtWidgets
    QT_API = "PySide6"
    Signal = QtCore.Signal
except ImportError:
    from PyQt6 import QtCore, QtGui, QtWidgets
    QT_API = "PyQt6"
    Signal = QtCore.pyqtSignal
