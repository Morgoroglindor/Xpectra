"""
report.py - a report of what is on screen (File > Report…):

    PDF     a title page (files, spectra, processing), the Spectra, Kinetics and Map plots (as in the figure editor),
            then the tables - peaks, fit results, kinetics - over as many pages as they take
    Excel   a sheet each: Files, Spectra (the ticked spectra as processed), Peaks, Kinetics, Fit results, Map
"""
import datetime
import os

import numpy as np
from matplotlib.backends.backend_pdf import PdfPages
from matplotlib.figure import Figure

import spectra
from version import __version__

A4 = (210, 297)                                             # mm
ROWS_PER_PAGE = 42


def tables(win):
    """{title: (header, rows)} of what has data now."""
    out = {}
    h, r = win.peaks_table()
    if r:
        out['Peaks'] = (h, r)
    h, r = win.fits_table()
    if r:
        out['Fit results'] = (h, r)
    wls = win.kinetics_wavelengths()
    rows = win.kinetics_rows(win.all_traces()) if wls else []
    cols = win.table_columns()
    if rows or cols:
        out['Analysis'] = win.kinetics_table(rows, wls, cols)
    return out


def summary(win):
    """Lines describing the session: files, spectra, processing."""
    tr = win.all_traces()
    o = win.options()
    proc = []
    if o.smooth_method != 'off':
        proc.append(f'smoothing {win.sm_method.currentText()}')
    if o.deriv:
        proc.append(f'derivative {o.deriv}')
    if win.base_mode.currentIndex():
        proc.append(f'baseline {win.base_mode.currentText()}')
    if o.normalize:
        proc.append(f'normalised in {o.norm_lo:g}–{o.norm_hi:g} nm')
    if win.diff_mode.currentIndex():
        proc.append(f'minus {win.diff_mode.currentText()}')
    lines = [f'{len(win.files)} files, {len(tr)} spectra ticked', 'Processing: ' + (', '.join(proc) or 'none')]
    lines += [f'  {f.path}' for f in win.files[:25]]
    if len(win.files) > 25:
        lines.append(f'  … and {len(win.files) - 25} more')
    return lines


def _cell(v):
    if isinstance(v, float):
        return '' if not np.isfinite(v) else f'{v:.5g}'
    return '' if v is None else str(v)


def write_pdf(win, path, panels=('spectra', 'kinetics', 'map'), font=8.0):
    from figure_dialog import render, MM
    W, H = A4
    with PdfPages(path) as pdf:
        f = Figure(figsize=(W * MM, H * MM))
        f.text(0.08, 0.94, 'Spectra viewer report', fontsize=18, fontweight='bold')
        f.text(0.08, 0.915, f'{datetime.datetime.now():%Y-%m-%d %H:%M} · Spectra viewer {__version__}', fontsize=9,
               color='0.4')
        y = 0.87
        for line in summary(win):
            f.text(0.08, y, line, fontsize=8 if line.startswith('  ') else 10, family='monospace' if line.startswith('  ') else None)
            y -= 0.018
        pdf.savefig(f)
        for name in panels:
            if name == 'kinetics' and not (win.kinetics_wavelengths() or win.table_columns()):
                continue
            if name == 'map' and not len(win.map_tab.values):
                continue
            fig = render(win, [name], 180, 130, font=font)
            page = Figure(figsize=(W * MM, H * MM))
            buf = _png(fig)
            ax = page.add_axes([15 / W, 1 - (20 + 130) / H, 180 / W, 130 / H]); ax.axis('off')
            ax.imshow(buf)
            page.text(15 / W, 1 - 14 / H, {'spectra': 'Spectra', 'kinetics': 'Analysis', 'map': 'Map'}[name],
                      fontsize=13, fontweight='bold')
            pdf.savefig(page, dpi=300)
        for title, (header, rows) in tables(win).items():
            for start in range(0, len(rows), ROWS_PER_PAGE):
                page = Figure(figsize=(H * MM, W * MM))     # landscape: the tables are wide
                page.text(0.04, 0.95, title + (f' ({start // ROWS_PER_PAGE + 1})' if len(rows) > ROWS_PER_PAGE else ''),
                          fontsize=12, fontweight='bold')
                ax = page.add_axes([0.04, 0.04, 0.92, 0.88]); ax.axis('off')
                chunk = [[_cell(v)[:40] for v in r] for r in rows[start:start + ROWS_PER_PAGE]]
                t = ax.table(cellText=chunk, colLabels=[str(c)[:30] for c in header], loc='upper left', cellLoc='left')
                t.auto_set_font_size(False); t.set_fontsize(6.5); t.auto_set_column_width(list(range(len(header))))
                for (r, _c), cell in t.get_celld().items():
                    cell.set_linewidth(0.3)
                    if r == 0:
                        cell.set_facecolor('#E3EEF3'); cell.get_text().set_fontweight('bold')
                pdf.savefig(page)
        d = pdf.infodict()
        d['Title'] = 'Spectra viewer report'; d['Creator'] = f'Spectra viewer {__version__}'
    win.redraw_now()


def _png(fig, dpi=300):
    import io
    from matplotlib import image
    b = io.BytesIO()
    fig.savefig(b, format='png', dpi=dpi, facecolor='white')
    b.seek(0)
    return image.imread(b)


def write_excel(win, path):
    from openpyxl import Workbook
    from openpyxl.styles import Font, PatternFill
    wb = Workbook()
    bold, fill = Font(bold=True), PatternFill('solid', fgColor='E3EEF3')

    def sheet(title, header, rows, first=False):
        ws = wb.active if first else wb.create_sheet()
        ws.title = title[:31]
        ws.append([str(h) for h in header])
        for c in ws[1]:
            c.font = bold; c.fill = fill
        for r in rows:
            ws.append([_xl(v) for v in r])
        ws.freeze_panes = 'A2'
        for col in ws.columns:
            width = max((len(str(c.value)) for c in list(col)[:200] if c.value is not None), default=8)
            ws.column_dimensions[col[0].column_letter].width = min(max(width + 2, 8), 45)
        return ws

    tr = win.all_traces()
    sheet('Files', ['File', 'Spectrum', 'Type', 'Unit', 'Collected', 'Path'],
          [[t.file_name, t.name, t.describe, t.y_label, t.info.get('Collection Time', ''), t.path] for t in tr], first=True)
    if tr:
        opts = win.options()
        sub = win._subtractor(tr, opts)
        data = []
        for t in tr:
            x, y = spectra.processed(t, opts)
            data.append((x, sub(t, x, y) if sub else y))
        same = all(len(x) == len(data[0][0]) and np.allclose(x, data[0][0]) for x, _y in data)
        if same:
            header = ['Wavelength (nm)'] + [t.label for t in tr]
            rows = [[float(data[0][0][i])] + [float(y[i]) for _x, y in data] for i in range(len(data[0][0]))]
        else:
            header = [h for t in tr for h in (f'{t.label} λ', t.label)]
            n = max(len(x) for x, _y in data)
            rows = [[v for x, y in data for v in ((float(x[i]), float(y[i])) if i < len(x) else (None, None))]
                    for i in range(n)]
        sheet('Spectra', header, rows)
    for title, (header, rows) in tables(win).items():
        sheet(title, header, rows)
    mt = win.map_tab
    if len(mt.values):
        source, key = mt.picker.state()
        sheet('Map', [spectra.variable_label(source, key)] + [f'{w:.2f}' for w in mt.grid],
              [[float(v)] + [float(z) for z in row] for v, row in zip(mt.values, mt.Z)])
    sheet('About', ['Item', 'Value'], [['Made', f'{datetime.datetime.now():%Y-%m-%d %H:%M}'],
                                       ['Program', f'Spectra viewer {__version__}']] +
          [['', line] for line in summary(win)])
    wb.save(path)


def _xl(v):
    if isinstance(v, (float, np.floating)):
        return None if not np.isfinite(v) else float(v)
    if isinstance(v, (np.integer,)):
        return int(v)
    return v


def write(win, path):
    if os.path.splitext(path)[1].lower() == '.xlsx':
        write_excel(win, path)
    else:
        write_pdf(win, path)
