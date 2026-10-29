"""
rangeslider.py - sliders for the plot axes, as under LC viewer's UV-vis spectrum:

    RangeSlider         two handles on one groove (a from-to range of floats); drag a handle, or the band between them
                        to move the whole range; valuesChanged(lo, hi) while dragging
    AxisRange           [from] [====RangeSlider====] [to] with a label: the typed limits and the slider stay in step
"""
from PyQt6 import QtCore, QtGui, QtWidgets

import theme

HANDLE = 7                                                  # handle radius (px)


class RangeSlider(QtWidgets.QWidget):
    valuesChanged = QtCore.pyqtSignal(float, float)

    def __init__(self, parent=None):
        super().__init__(parent)
        self.setMinimumHeight(22); self.setMinimumWidth(120)
        self.setSizePolicy(QtWidgets.QSizePolicy.Policy.Expanding, QtWidgets.QSizePolicy.Policy.Fixed)
        self.setMouseTracking(True)
        self._min, self._max = 0.0, 1.0
        self._lo, self._hi = 0.0, 1.0
        self._drag = None                                   # 'lo', 'hi' or ('band', start value, lo, hi)

    # -------------------------------------------------------------------------------------------- values
    def setBounds(self, a, b):
        if not b > a:
            b = a + 1.0
        self._min, self._max = float(a), float(b)
        self._lo = min(max(self._lo, self._min), self._max); self._hi = min(max(self._hi, self._lo), self._max)
        self.update()

    def bounds(self):
        return self._min, self._max

    def setValues(self, lo, hi, emit=False):
        lo, hi = sorted((float(lo), float(hi)))
        self._lo, self._hi = max(lo, self._min), min(hi, self._max)
        self.update()
        if emit:
            self.valuesChanged.emit(self._lo, self._hi)

    def values(self):
        return self._lo, self._hi

    # -------------------------------------------------------------------------------------------- geometry
    def _span(self):
        return HANDLE + 2, self.width() - HANDLE - 2

    def _x(self, v):
        a, b = self._span()
        return a + (v - self._min) / (self._max - self._min) * (b - a)

    def _v(self, x):
        a, b = self._span()
        return self._min + (min(max(x, a), b) - a) / (b - a) * (self._max - self._min)

    # -------------------------------------------------------------------------------------------- painting
    def paintEvent(self, _e):
        p = QtGui.QPainter(self); p.setRenderHint(QtGui.QPainter.RenderHint.Antialiasing)
        T, acc = theme.T, QtGui.QColor(theme.current_accent)
        cy = self.height() / 2
        a, b = self._span()
        p.setPen(QtCore.Qt.PenStyle.NoPen)
        p.setBrush(QtGui.QColor(T['groove']))
        p.drawRoundedRect(QtCore.QRectF(a, cy - 2, b - a, 4), 2, 2)
        x0, x1 = self._x(self._lo), self._x(self._hi)
        p.setBrush(QtGui.QColor(T.get('accent2', theme.current_accent)) if self.isEnabled() else QtGui.QColor(T['disabled']))
        p.drawRoundedRect(QtCore.QRectF(x0, cy - 2, max(x1 - x0, 1), 4), 2, 2)
        for x in (x0, x1):
            p.setBrush(acc if self.isEnabled() else QtGui.QColor(T['disabled']))
            p.setPen(QtGui.QPen(QtGui.QColor(T['card']), 2))
            p.drawEllipse(QtCore.QPointF(x, cy), HANDLE, HANDLE)
        p.end()

    # -------------------------------------------------------------------------------------------- mouse
    def mousePressEvent(self, e):
        x = e.position().x()
        x0, x1 = self._x(self._lo), self._x(self._hi)
        if abs(x - x0) <= HANDLE + 2 and abs(x - x0) <= abs(x - x1):
            self._drag = 'lo'
        elif abs(x - x1) <= HANDLE + 2:
            self._drag = 'hi'
        elif x0 < x < x1:
            self._drag = ('band', self._v(x), self._lo, self._hi)
        else:                                               # outside the range: move the nearer end there
            self._drag = 'lo' if x < x0 else 'hi'
            self.mouseMoveEvent(e)

    def mouseMoveEvent(self, e):
        x = e.position().x()
        if self._drag is None:
            x0, x1 = self._x(self._lo), self._x(self._hi)
            near = min(abs(x - x0), abs(x - x1)) <= HANDLE + 2
            self.setCursor(QtCore.Qt.CursorShape.SizeHorCursor if near else
                           QtCore.Qt.CursorShape.OpenHandCursor if x0 < x < x1 else QtCore.Qt.CursorShape.ArrowCursor)
            return
        v = self._v(x)
        if self._drag == 'lo':
            self._lo = min(v, self._hi)
        elif self._drag == 'hi':
            self._hi = max(v, self._lo)
        else:
            _b, start, lo, hi = self._drag
            d = min(max(v - start, self._min - lo), self._max - hi)
            self._lo, self._hi = lo + d, hi + d
        self.update()
        self.valuesChanged.emit(self._lo, self._hi)

    def mouseReleaseEvent(self, _e):
        self._drag = None


class AxisRange(QtWidgets.QWidget):
    """'Wavelength' [from] [=====] [to]: changed(lo, hi) when the user moves the slider or types a limit."""
    changed = QtCore.pyqtSignal(float, float)

    def __init__(self, label, decimals=1, suffix='', parent=None):
        super().__init__(parent)
        h = QtWidgets.QHBoxLayout(self); h.setContentsMargins(0, 0, 0, 0); h.setSpacing(6)
        self.label = QtWidgets.QLabel(label); self.label.setMinimumWidth(70)
        self.lo = QtWidgets.QDoubleSpinBox(); self.hi = QtWidgets.QDoubleSpinBox()
        for s in (self.lo, self.hi):
            s.setDecimals(decimals); s.setRange(-1e9, 1e9); s.setKeyboardTracking(False); s.setFixedWidth(92)
            if suffix:
                s.setSuffix(suffix)
            s.setButtonSymbols(QtWidgets.QAbstractSpinBox.ButtonSymbols.NoButtons)
        self.slider = RangeSlider()
        h.addWidget(self.label); h.addWidget(self.lo); h.addWidget(self.slider, 1); h.addWidget(self.hi)
        self.slider.valuesChanged.connect(self._from_slider)
        self.lo.valueChanged.connect(self._from_fields); self.hi.valueChanged.connect(self._from_fields)
        self._quiet = False

    def set_decimals(self, d):
        for s in (self.lo, self.hi):
            s.setDecimals(d)

    def show_range(self, bounds, values):
        """Show the axis without emitting: slider bounds (the data's extent) and the current limits."""
        self._quiet = True
        try:
            a, b = bounds
            lo, hi = values
            self.slider.setBounds(min(a, lo), max(b, hi))
            self.slider.setValues(lo, hi)
            self.lo.setValue(lo); self.hi.setValue(hi)
        finally:
            self._quiet = False

    def _from_slider(self, lo, hi):
        if self._quiet:
            return
        self._quiet = True
        self.lo.setValue(lo); self.hi.setValue(hi)
        self._quiet = False
        self.changed.emit(lo, hi)

    def _from_fields(self, *_):
        if self._quiet:
            return
        lo, hi = self.lo.value(), self.hi.value()
        if hi <= lo:
            return
        a, b = self.slider.bounds()
        self._quiet = True
        self.slider.setBounds(min(a, lo), max(b, hi)); self.slider.setValues(lo, hi)
        self._quiet = False
        self.changed.emit(lo, hi)
