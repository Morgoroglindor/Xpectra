"""
plotcanvas.py - a matplotlib plot inside Qt with the viewer's mouse handling, the same on every plot:

    drag (left button)      zoom to the box               click (no drag)   on_click(x)  (e.g. move the lambda cursor)
    wheel                   zoom x around the mouse       Ctrl+wheel        zoom y
    right drag              pan                           double-click / F  whole range again, y automatic
"""
from matplotlib.backends.backend_qtagg import FigureCanvasQTAgg
from matplotlib.figure import Figure
from matplotlib.patches import Rectangle
from PyQt6 import QtCore

import theme

DRAG_PX = 5                                                 # less movement than this is a click


class PlotCanvas(FigureCanvasQTAgg):
    def __init__(self, parent=None):
        self.fig = Figure(figsize=(7, 4), layout='constrained')
        super().__init__(self.fig)
        self.setParent(parent)
        self.setFocusPolicy(QtCore.Qt.FocusPolicy.ClickFocus)
        self.ax = self.fig.add_subplot(111)
        self.ax2 = None                                     # a right-hand axis (twinx) the owner may add; styled too
        self.view = None                                    # (xlim, ylim) the user zoomed to, or None = automatic
        self.on_click = None                                # callables set by the owner
        self.on_hover = None
        self.on_reset = None
        self._press = None                                  # (button, x px, y px, xdata, ydata, xlim, ylim)
        self._box = None
        for ev, fn in (('button_press_event', self._down), ('motion_notify_event', self._move),
                       ('button_release_event', self._up), ('scroll_event', self._wheel),
                       ('key_press_event', self._key)):
            self.mpl_connect(ev, fn)

    # -------------------------------------------------------------------------------------------- look
    def style(self):
        """Theme colours on the figure (call after drawing into the axes)."""
        T = theme.T
        self.fig.set_facecolor(T['fig_bg'])
        ax = self.ax
        ax.set_facecolor(T['fig_bg'])
        for s in ax.spines.values():
            s.set_color(T['fig_fg'])
        ax.tick_params(colors=T['fig_fg'], which='both')
        ax.xaxis.label.set_color(T['fig_fg']); ax.yaxis.label.set_color(T['fig_fg']); ax.title.set_color(T['fig_fg'])
        ax.grid(True, color=T['fig_grid'], lw=0.6)
        ax.set_axisbelow(True)
        if self.ax2 is not None:
            for s in self.ax2.spines.values():
                s.set_color(T['fig_fg'])
            self.ax2.tick_params(colors=T['fig_fg'], which='both')
            self.ax2.yaxis.label.set_color(T['fig_fg'])
        leg = ax.get_legend()
        if leg is not None:
            leg.get_frame().set_facecolor(T['fig_bg']); leg.get_frame().set_edgecolor(T['fig_grid'])
            for t in leg.get_texts():
                t.set_color(T['fig_fg'])

    def apply_view(self):
        """After a redraw: keep the user's zoom, or let matplotlib fit the data."""
        if self.view:
            self.ax.set_xlim(self.view[0]); self.ax.set_ylim(self.view[1])

    def reset_view(self):
        self.view = None
        if self.on_reset:
            self.on_reset()

    # -------------------------------------------------------------------------------------------- mouse
    def _in(self, e):
        """The event over the plot, in the main axis' data units (also over the right-hand axis, which lies on top)."""
        if e.inaxes is None or e.inaxes not in (self.ax, self.ax2):
            e.xdata = e.ydata = None
            return False
        if e.inaxes is not self.ax:
            e.xdata, e.ydata = self.ax.transData.inverted().transform((e.x, e.y))
        return True

    def _down(self, e):
        if not self._in(e):
            return
        if e.dblclick:
            self.reset_view(); return
        self._press = (e.button, e.x, e.y, e.xdata, e.ydata, self.ax.get_xlim(), self.ax.get_ylim())

    def _move(self, e):
        inside = self._in(e)
        if self.on_hover:
            self.on_hover(e.xdata, e.ydata)
        if not self._press or not inside:
            return
        btn, px, py, x0, y0, xl, yl = self._press
        if btn == 1 and (abs(e.x - px) > DRAG_PX or abs(e.y - py) > DRAG_PX):
            if self._box is None:
                self._box = Rectangle((x0, y0), 0, 0, fill=True, alpha=0.12, lw=1, ls='--',
                                      ec=theme.T['fig_fg'], fc=theme.current_accent, zorder=10)
                self.ax.add_patch(self._box)
            self._box.set_bounds(min(x0, e.xdata), min(y0, e.ydata), abs(e.xdata - x0), abs(e.ydata - y0))
            self.draw_idle()
        elif btn == 3:                                      # pan: move the limits by the mouse travel (in data units)
            inv = self.ax.transData.inverted()
            (ax0, ay0), (ax1, ay1) = inv.transform((px, py)), inv.transform((e.x, e.y))
            dx, dy = ax1 - ax0, ay1 - ay0
            self.ax.set_xlim(xl[0] - dx, xl[1] - dx); self.ax.set_ylim(yl[0] - dy, yl[1] - dy)
            self.view = (self.ax.get_xlim(), self.ax.get_ylim())
            self.draw_idle()

    def _up(self, e):
        if not self._press:
            return
        btn, px, py, x0, y0, *_ = self._press
        self._press = None
        if self._box is not None:
            x, y, w, h = self._box.get_x(), self._box.get_y(), self._box.get_width(), self._box.get_height()
            self._box.remove(); self._box = None
            if w > 0 and h > 0:
                xl = (x, x + w) if self.ax.get_xlim()[0] < self.ax.get_xlim()[1] else (x + w, x)
                self.view = (xl, (y, y + h))
                self.apply_view()
            self.draw_idle()
        elif btn == 1 and abs(e.x - px) <= DRAG_PX and abs(e.y - py) <= DRAG_PX and self.on_click and x0 is not None:
            self.on_click(x0)

    def _wheel(self, e):
        if not self._in(e):
            return
        f = 0.8 if e.button == 'up' else 1.25
        ctrl = 'control' in (e.key or '') or 'ctrl' in (e.key or '')
        if ctrl:
            lo, hi = self.ax.get_ylim(); c = e.ydata
            self.ax.set_ylim(c - (c - lo) * f, c + (hi - c) * f)
        else:
            lo, hi = self.ax.get_xlim(); c = e.xdata
            self.ax.set_xlim(c - (c - lo) * f, c + (hi - c) * f)
        self.view = (self.ax.get_xlim(), self.ax.get_ylim())
        self.draw_idle()

    def _key(self, e):
        if e.key in ('f', 'F'):
            self.reset_view()
