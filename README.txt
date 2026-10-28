Spectra viewer - Varian / Agilent Cary spectra: UV-vis (Cary 50: .DSW, baselines .BSW), fluorescence (Cary Eclipse:
.FBSW, .FDSW), the .csv the instruments export, and kinetics tables. (Called "UV viewer" up to version 0.2.)

Run from source:   pip install -r requirements.txt  ;  python spectra_viewer.py [file.DSW | file.FBSW | folder ...]
Windows installer: double-click BUILD_INSTALLER.bat; it creates installer_output\SpectraViewer_Setup.exe
                   (it upgrades an installed "UV viewer": same folder, its old program file and shortcuts removed)
Tests:             pip install -r requirements-dev.txt  ;  python -m pytest
                   (tests\test_real_files.py also runs on real files when SPV_SAMPLES names a folder of Cary files;
                   when the instrument's .csv export sits next to a scan, the numbers are checked against it)

Files
  spectra_viewer.py  window + entry point: file list, Spectra tab, Kinetics tab, export
  cary_reader.py   reads .DSW / .BSW / .FBSW / .FDSW / .csv into Trace objects (name, x, y, the stored text, parsed
                   parameters, kind = absorbance / fluorescence) and kinetics tables into Column objects
  spectra.py       display processing (smooth, zero, normalise, masking), value at a wavelength, peaks, kinetics, CSV
  plotcanvas.py    matplotlib panels on a shared x axis with the mouse handling (box zoom, wheel, pan, F = reset,
                   click = lambda cursor)
  theme.py, icons.py, applog.py   look (light / dark), toolbar icons, log file + crash dialog - copied from LC_viewer
  version.py       the version number (About box and installer)
  tools\make_icon.py   draws spectraviewer.ico

The file format (no documentation; worked out from the files and checked against the instruments' CSV exports)
  A length byte + "Varian UV-VIS-NIR", "TContinuumStore", then per scan: a header, the points as little-endian float32
  pairs (wavelength, absorbance or intensity) in scan order, an int32-length-prefixed name ("sample1"), and
  int32-length-prefixed text lines (collection time, operator, software, parameter list, method log). A file can hold
  several scans (the instrument keeps adding scans to the open file). Multi-cell runs save the samples and the cell
  blanks ("Cell1 Blank") together, often as .BSW. The .csv export holds only the samples.
  The Cary Eclipse (fluorescence) writes the same container; its text says "Data mode  Fluorescence", "Scan mode
  Emission", "Ex. Wavelength (nm)", the slits. Checked: 110 Cary 50 scans (2026-09) and 46 Eclipse scans (2026-10).
  The reader finds each run of evenly stepping (x, y) pairs that is followed by a name; the headers are not decoded.

Using it
  Open: Ctrl+O (files), Ctrl+Shift+O (a folder: its Cary files, and the .csv files that are not just the export of one
    of them), File > Open recent, or drop files / folders on the window.
    Ctrl+PgUp / Ctrl+PgDn replace the selected file by the previous / next file of its folder.
  List: tick the spectra to show; double-click the colour square to change it. Details = what the instrument stored.
    Fluorescence scans show their mode and excitation (· emission, Ex 445 nm).
    Multi-cell runs store the cell blanks (Cell1 Blank, Cell2 Blank) in every file; they are hidden by default.
  Plot: drag a box to zoom, wheel zooms the wavelengths (Ctrl+wheel the y axis), right-drag pans, double-click or F
    shows everything. Click to place the lambda cursor; Ctrl+Left / Ctrl+Right move it by 1 nm.
  Display (as in LC viewer): Overlay; Normalize (each spectrum divided by its maximum in the normalise range); Stack
    (each on its own level above the one before; spacing in heights of the tallest spectrum of its panel - 1.1 = no
    overlap, smaller = waterfall). Savitzky-Golay smoothing, zero at a wavelength.
  UV-vis and fluorescence together: Layout Panels = absorbance above, fluorescence below, one wavelength axis (x zoom
    and pan move both, y each its own), like LC viewer's PDA and MS plots; One plot = together, fluorescence on a
    right-hand axis (Normalize: one scale - absorption against emission, the Stokes shift).
  Table under the plot: type (UV-vis / Fluor. emission, Ex 445 nm), lambda max (the highest band inside the search
    range, else the highest point), its value, the value at the cursor (optionally averaged), the peaks.
  Mask cutoff / scatter (on by default) draws faintly, and leaves out of lambda max, peaks, kinetics, the y scale and
    the exported spectra (empty cells), what is not the sample's spectrum:
    UV-vis: below the solvent cutoff the Cary reads 10.0 (no light) or jumps about - the last 10.0 reading and the
      jittery stretch up to 40 nm above it, or without 10.0 readings the jittery stretch at the short end (3+ points
      within 100 nm of it). On the Cary 50 files of 2026-09 it lands at 205-250 nm.
    Fluorescence: scattered excitation light - Ex +- (both slits added) and the tail beyond it while the signal keeps
      falling (up to 2 more of that width), and the second order at 2 x Ex +- 1.5 x (both slits) (broader); for an
      excitation scan the same around Em and Em / 2. Readings at the detector ceiling (1000 a.u.) too.
    Peaks also need 0.005 at least (a flat blank has none) and are searched in each unmasked stretch on its own.
  Kinetics (Ctrl+K): the value at one or more wavelengths against time over the ticked spectra. Time from the file
    name (..._t30min, ..._t2h, ..._t0_...) or the collection time stored in the file; "automatic" uses the names when
    any of them holds a time. A / A0 divides each series by its first point. When the same spectrum name comes back
    in several files (multi-cell runs: reacao, controle; a trailing number is ignored, so controle_50 is in the
    controle series), each name is its own series. "Scan name" takes the time from a number ending the scan name
    (controle_50 = 50 min: a control on its own clock) and from the file name for the others.
  Kinetics tables: a CSV whose first column is time (tempo_min, time (h), t_s; separator , ; or tab) opens as a table:
    each other column is listed (tick it) and plotted in the Kinetics tab against minutes, next to the series from
    spectra; wavelength columns (lambda_maximo_nm) go on a right-hand nm axis. A CSV whose first column is wavelength
    opens as spectra, one per column.
  Export: Ctrl+E = CSV of what the open tab shows (the ticked spectra after the display options, or the kinetics
    table); File menu: peaks table, kinetics table. Ctrl+S = figure (PNG 300 dpi / SVG / PDF, light theme).

Settings (theme, window position, recent files, the display options) are kept in the registry
(HKCU\Software\SpectraViewer; "UV viewer" kept its own under UVViewer); SPV_SETTINGS_FILE=file.ini moves them to a file
(the tests do this).
Log file: %APPDATA%\SpectraViewer\spectraviewer.log
