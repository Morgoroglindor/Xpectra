Xpectra - Varian / Agilent Cary spectra: UV-vis (Cary 50: .DSW, baselines .BSW, scanning kinetics .BSK),
fluorescence (Cary Eclipse: .FBSW, .FDSW), the .csv the instruments export, and kinetics tables. (Called "UV viewer" up
to version 0.2, "Spectra viewer" up to 0.12.)

Run from source:   pip install -r requirements.txt  ;  python spectra_viewer.py [file.DSW | file.FBSW | folder ...]
Windows installer: double-click BUILD_INSTALLER.bat; it creates installer_output\Xpectra_Setup.exe
                   (it upgrades an installed "UV viewer": same folder, its old program file and shortcuts removed)
Tests:             pip install -r requirements-dev.txt  ;  python -m pytest
                   (tests\test_real_files.py also runs on real files when SPV_SAMPLES names a folder of Cary files;
                   when the instrument's .csv export sits next to a scan, the numbers are checked against it)

Files
  spectra_viewer.py  window + entry point: file list, Spectra tab, Kinetics tab, export
  map_tab.py       the Map tab: heat map of a series with the selected spectrum and the value at the selected wavelength
  series_widgets.py  the series variable picker, the fit controls and the series plot (Kinetics, Map; kept in step)
  fitting.py       the fit models, starting values, errors, R², half-lives
  cary_reader.py   reads .DSW / .BSW / .FBSW / .FDSW / .csv into Trace objects (name, x, y, the stored text, parsed
                   parameters, kind = absorbance / fluorescence) and kinetics tables into Column objects
  spectra.py       processing (masking, smoothing, derivatives, zero, normalise), value at a wavelength, peaks, the
                   series variable (time, pH, Ex, ...), series and map matrices, CSV
  plotcanvas.py    matplotlib panels on a shared x axis with the mouse handling (box zoom, wheel, pan, F = reset,
                   click = lambda cursor); limits set from outside (the axis sliders) and reported back
  rangeslider.py   the two-handle range slider and the axis row ([from] [=====] [to]) under the spectra
  theme.py, icons.py, applog.py   look (light / dark), toolbar icons, log file + crash dialog - copied from LC_viewer
  version.py       the version number (About box and installer)
  tools\make_icon.py   draws xpectra.ico

The file format (no documentation; worked out from the files and checked against the instruments' CSV exports)
  A length byte + "Varian UV-VIS-NIR", "TContinuumStore", then per scan: a header, the points as little-endian float32
  pairs (wavelength, absorbance or intensity) in scan order, an int32-length-prefixed name ("sample1"), and
  int32-length-prefixed text lines (collection time, operator, software, parameter list, method log). A file can hold
  several scans (the instrument keeps adding scans to the open file). Multi-cell runs save the samples and the cell
  blanks ("Cell1 Blank") together, often as .BSW. The .csv export holds only the samples.
  The Cary Eclipse (fluorescence) writes the same container; its text says "Data mode  Fluorescence", "Scan mode
  Emission", "Ex. Wavelength (nm)", the slits. Checked: 110 Cary 50 scans (2026-09) and 46 Eclipse scans (2026-10).
  Scanning kinetics (.BSK, "Scanning Kinetics" software) uses it too: every cycle scans each cell (Sample1_1,
  Sample2_1, Sample1_2, ...: cell_cycle), and each scan's text ends with "[Time] , 3.000" - minutes since the start of
  the run, more precise than the collection clock (whole seconds, the same for the cells of a cycle). Stored with
  them: the run's baselines (Blank1, Blank2, ... - or named after the solvent, e.g. MeOH: spectra without a [Time])
  and time traces made in the software (Sample1_1_534.90_1: absorbance at 534.90 nm against time, from t = 0).
  The reader makes the scans spectra (time variable "kinetics run", one series per cell), the baselines blanks
  (hidden), and the time traces kinetics columns (Kinetics tab). Checked: 12 .BSK files of 2026-02/03 (up to 490
  scans) against their CSV exports. A .BSK saved before the run ended lacks the last cycles its CSV export has.
  The reader finds each run of evenly stepping (x, y) pairs that is followed by a name, and extends it back over
  earlier pairs with the same step (a time trace starting at 0); the headers are not decoded. It searches a few kB
  after each scan first (a 490-scan file opens in under a second).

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
    overlap, smaller = waterfall; heights measured inside the peak range). Zero at a wavelength.
  Sliders (as under LC viewer's spectrum): a range slider for the wavelength and one for the absorbance / intensity
    under the spectra - drag an end, or the band between the ends to move the range, or type the limits. Moving Y
    switches Auto Y off; Auto Y on = y follows the spectra again; Reset axes (F) = everything. Mouse zooms move the
    sliders too. With UV-vis and fluorescence in two panels a drop-down picks the panel the Y slider sets. The lambda
    cursor has its own slider (0.5 nm steps); the Map has one for the wavelength and one for the moment / pH / ...
  Smoothing and derivatives (third row of the display bar):
    Smoothing: Savitzky-Golay (window in points, polynomial order), moving average (window) or Gaussian (sigma, nm).
    Derivative: 1st or 2nd, by Savitzky-Golay (the window polynomial's derivative: smooths as it goes; window, order)
      or finite differences (point to point after the smoothing). Each unmasked stretch is resampled to an even step
      (the Cary's steps wander ~10 %), processed, and read back at the original wavelengths. Checked on a Gaussian band:
      zero crossing / minimum at the band centre, slope and curvature as calculated.
    On a 2nd derivative the bands are minima: those are marked (^) and listed as peaks / lambda max. The y scale of a
    derivative comes from the peak range (the solvent-cutoff edge would swamp it). Everything downstream -
    Kinetics, Map, exported spectra - uses the processed spectra.
  Kinetics analysis only in the Kinetics tab (and beside the Map): the Spectra tab shows spectra; its lambda cursor
    and "Use in kinetics" send a wavelength to the Kinetics tab (0.5.3; before, a series plot sat beside the spectra).
  Series variable (Kinetics, Map - one setting for both): time from the file name / the scan name /
    the collection time (or automatic), pH from the file name (..._pH7), the excitation or emission wavelength
    (fluorescence: from the instrument's text, else Ex445 / Em520 in the name), the number after a text you type
    (e.g. "c" for ..._c50), or the order in the list.
  Fit (Kinetics, Map - one setting for both): First order y = A·e^(-kx) + C (decay, or rise with A
    < 0), first order without offset, two exponentials (fast one first), second order y = A/(1 + kx) + C, linear,
    titration y = low + (high - low)/(1 + 10^(n(pKa - x))). Optional x range. Starting values from the data (the rates
    tried over the x range), scipy curve_fit; results: each parameter +- standard error, t½ (and tau), R². A warning
    names parameters whose error exceeds their value (too many parameters for the data). File > Export the fit results.
  Map (Ctrl+M): the spectra of one series (one kind; one multi-cell series) as a heat map, wavelength across and the
    series variable up; scans with the same value (replicates) are averaged; masked regions blank. Under it the
    spectrum of the selected row (the others grey), beside it the value at the selected wavelength against the
    variable (with the fit). Click the map: that row and wavelength; click the spectrum: that wavelength; Up / Down,
    Left / Right step. Starts at the lambda cursor, else the main band. Colours: viridis ... RdBu_r; scale over the
    peak range: full, robust (1-99 %, default) or symmetric around 0 (derivatives); steps or interpolated rows.
  UV-vis and fluorescence together: Layout Panels = absorbance above, fluorescence below, one wavelength axis (x zoom
    and pan move both, y each its own), like LC viewer's PDA and MS plots; One plot = together, fluorescence on a
    right-hand axis (Normalize: one scale - absorption against emission, the Stokes shift).
  Series separated automatically: when a file holds several series - the cells of a kinetics run (Sample1_k,
    Sample2_k, ...), reacao / controle - the list shows a branch per series ("Sample1 (97 scans, 0-480 min)"; ticking
    it ticks all its scans), plus "Baselines" and "Time traces". A kinetics run's cells are coloured each in its own
    shade (Blues, Reds, Greens, ...), light for the early scans to dark for the late ones (one cell: viridis).
    Layout "Panel per series" = one panel per series on a shared wavelength axis (8 at most). File > Export each
    series to its own CSV = one CSV of the ticked spectra per series, named <file>_<series>.csv.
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
  Kinetics (Ctrl+K): empty until a wavelength is chosen (type one or more, or "Use in kinetics" under the spectra;
    not remembered between sessions). "only from ... to" keeps the spectra (and table rows) whose x - time, pH, the
    condition - lies in that interval; the fit's own x range narrows further.
    Then the value at those wavelengths against time over the ticked spectra. Time from the file
    name (..._t30min, ..._t2h, ..._t0_...) or the collection time stored in the file; "automatic" uses the names when
    any of them holds a time. A / A0 divides each series by its first point. When the same spectrum name comes back
    in several files (multi-cell runs: reacao, controle; a trailing number is ignored, so controle_50 is in the
    controle series), each name is its own series. "Scan name" takes the time from a number ending the scan name
    (controle_50 = 50 min: a control on its own clock) and from the file name for the others.
  Kinetics tables: a CSV whose first column is time (tempo_min, time (h), t_s; separator , ; or tab) opens as a table:
    each other column is listed (tick it) and plotted in the Kinetics tab against minutes, next to the series from
    spectra; wavelength columns (lambda_maximo_nm) go on a right-hand nm axis. A CSV whose first column is wavelength
    opens as spectra, one per column.
  Export: Ctrl+E = CSV of what the open tab shows (the ticked spectra after the display options, the kinetics table,
    or the map: a row per series value, a column per wavelength); File menu: peaks table, kinetics table, map, fit
    results. Ctrl+S = figure of the open tab; File > Save the Map's series plot = the plot beside the map
    (PNG 300 dpi / SVG / PDF, light theme).
  Baseline (Spectra tab): the value at lambda1, the mean over lambda1-lambda2, or the line lambda1 -> lambda2 subtracted.
  Subtract: difference spectra (minus the first of each series, or minus a reference: right-click > Use as reference).
  Isosbestic: the points where (75 % or more of) the spectra of a series cross the first within +-6 nm, away from the
    scan ends and from flat baseline; the status bar gives the spread there (large = not a clean A -> B).
  Bands...: Gaussian / Lorentzian bands, in energy by default (absorption bands are symmetric in cm-1).
  Kinetics: concentration (c = A / (eps l), in uM), global fits with shared parameters, residuals, a fit results table,
    Arrhenius / Eyring from the fitted k of series at several temperatures (T typed, or read from names like 40C).
  Map: minus first, contours, logarithmic colours; Components (SVD) (species = components to 99.9 % of the variance);
    pKa (whole spectrum): variable projection - for each set of pKa the forms' spectra by linear least squares, the
    pKa by non-linear least squares over every wavelength. HaloBeet titration (Dados Alexandre, pH 2-11, 350-700 nm):
    pKa = 3.28 +- 0.01 (R2 0.994); a second pKa barely improves it.
  EEM (Analysis menu): one sample's emission at several Ex as a map up Ex.
  Quantum yield (Analysis menu): relative method, single point or gradient (lines through the origin), n2 correction,
    optional 1 - 10^-A. Standards: Brouwer, Pure Appl. Chem. 83, 2213 (2011) - editable.
  Sessions: File > Save the session / Open a session (.spvs, JSON: file paths absolute and relative to the session).
  Figure for publication (Ctrl+Shift+S): matplotlib sub-figures, one per tab, drawn again in the light theme at the
    journal width; font / line width / grid / panel letters; PNG, TIFF (LZW), SVG, PDF, EPS.
  Report: PDF (summary, plots, tables over pages) or Excel (openpyxl: Files, Spectra, Peaks, Kinetics, Fit results,
    Map, About).
  Paper-style plots (View menu; "Paper style" in the figure editor): as in Esteves et al., J. Nat. Prod. 2025, 88,
    2301 - open axes, ticks out, Arial; time series grey (light -> black) with t0 orange and up/down arrows at the
    bands that change most from the first spectrum to the last; kinetics as markers with red fits; d2 axis inverted.
  Kinetics: time in min / h / s; epsilon presets HaloBeet 58000 and HBt (pH 7) 27000 M-1 cm-1 (1 cm) - EPS_PRESETS
    in spectra_viewer.py (removed in 0.8.0: epsilon is typed per wavelength in the Analysis tab).
  Spectra tab: Abs slider vertical on the left of the plot, settings in fold-up sections on the right (Section in
    spectra_viewer.py; open/closed remembered as panel/<title>). Lines & colours: COLOR_SCHEMES gradients, line width.
  Analysis tab (0.8.0, was Kinetics): settings in fold-up sections on the right; WavelengthTable (lambda + epsilon per
    row, saved in sessions and as options/k_wl_rows); its own Plot shape (k_aspect, k_custom_aspect).
  graph_tools.py (0.9.0, Origin-style tools): GraphTools mixed into MainWindow - finish_plot() after each Spectra /
    Analysis drawing (axis_opts, legend_names, annots); Plot details (curve), AxisDialog, LegendDialog, annotations
    (plain dicts, drawn by draw_annotations, moved through PlotCanvas.on_grab / on_release), styles (settings "styles",
    JSON), undo (note_state after each redraw: JSON snapshots). CompareDialog (fitting.compare, AICc), RateDialog
    (fitting.rate_order), IntegrateDialog, MathDialog, DilutionDialog (trace.factor), run_batch / BatchDialog,
    WorksheetDialog, write_origin. trace.blank and trace.factor act in spectra._processed, so everything follows.
    fitting: 'abc' (A -> B -> C; the same function as exp2), register_custom (a parsed equation, only arithmetic and
    _FUNCS allowed), FitResult.band, information. cary_reader: read_excel, read_table for .txt / .dat, _table_rows.
  0.17.0: ε from c₀ (Analysis > Wavelengths): A/(c₀·l) of the reference spectrum, and from a kinetics fit the ε at the
    start (the fit at x = 0) and at the end (the plateau) in an ε tab (eps_from_fits). Stern-Volmer and 1:1 binding
    fits (fitting 'sv', 'binding'), F₀/F plot. A note when absorbance spectra sit below zero at their long end, with
    a one-click 'At λ' zero (spectra.below_zero, _check_offset).
  0.16.3: files move up / down in the list (arrows under it, Alt+Up / Alt+Down, right-click; move_files) or sort by name with
    numbers in order (sort_files); the plots, legends and tables follow the list's order.
  0.16.2: Shimadzu UVProbe .spc (an OLE file, not the Galactic SPC: other_formats.read_uvprobe), checked on UV-1800 files.
  0.16.1: notebook links (xpectra://) open files only from the notebook this computer is connected to: a link
    naming another server is refused, never followed, so it cannot collect the access key; the connection
    accepts https:// addresses only (http:// for this PC). 0.16.0: send to the lab notebook, open xpectra:// links.
  0.15.2: stored baselines start unticked (drawn only on purpose, never a kinetics point). Series bar above the
    tabs: all, or one series at a time (Ctrl+PgUp / Ctrl+PgDown; all_traces(series=...)). Two folders open
    together: an instrument-numbered scan name (sample4, one scan a file) or a name met once goes by its file name
    (series_of); the name / clock check runs per series. Analysis: the fit results in a short scrolling box, the
    ones that cannot be fitted on one line; legends never squeeze the plot (fit_legend: set_in_layout(False)); no
    confidence band for a fit whose parameters the data do not fix; fit lines in the legend only for 3 series or fewer.
  0.15.1: a multi-cell .BSW keeps each cell's baseline after the scans, under the same names, in a TBaselineStore
    section: read as baselines (cary_reader.parse_binary; a 'Baselines' branch, hidden, out of the kinetics) - they
    made a flat line at ~0.8 Abs in every series. Series also by file name without its time (spectra.file_key,
    series_of): NaOH_t5min / KOH_t5min with scans all 'sample1'; both when the same scan names come in two series of
    files. Checked on Desktop\Novembro\Cinetica_malona: the scans match the instrument's .csv exports.
  0.15.0: files that do not open listed under the list (show_broken; an empty Cary file says so), replicates averaged
    with SD error bars (spectra.average_replicates, k_avg) and names checked against the clock (clock_mismatches),
    worked-out ε from a chosen spectrum (eps_ref), CD as Δε / [θ] / [θ] per residue (Options.cd_*), an energy or
    wavenumber axis on top (energy_axis), File > Save for a journal (figure_dialog.quick_save), Stokes shift
    (graph_tools.StokesDialog), Bruker OPUS and Renishaw .wdf (other_formats.read_opus / read_wdf; checked on
    spectrochempy_data's test files: A = 2.72740 at 2303.87 cm⁻¹ as spectrochempy reads it), folding settings
    panels and tables (Fold, set_folds), the x title of IR + Raman panels (was 'Wavelength (nm)').
  0.14.0: 2nd-derivative panel beside the spectra (PlotCanvas.layout(side=True); panel_at by x); legend: on / off
    and size in Display, right-click Hide / larger / smaller, wheel over it (on_wheel), fit_legend shrinks one too big;
    Analysis 'Values from' (k_signal, kin_options: the spectra or their derivatives); ε worked out at the other
    wavelengths from the first typed one and the first spectrum (WavelengthTable.set_derived, _derive_eps).
  0.13.1: times in file names without the t: '_10min', '_40min1', '_40_min2', '_2h', '_30s' (spectra._T_UNIT).
  0.13.0: renamed Xpectra (exe Xpectra.exe, settings HKCU\Software\Xpectra copied from SpectraViewer on the first start,
    log %APPDATA%\Xpectra). Tabs by radiation instead of by kind: UV-vis (absorbance, fluorescence, CD), Infrared
    (IR, Raman), X-ray; Show boxes leave kinds out; the + Combine tabs are gone (0.12 sessions open in their radiation tab).
  0.12.4: PerkinElmer IR (other_formats.read_pe_sp, read_pe_asc), checked on 4 real .sp files against their .asc exports.
  0.12.3: each graph its own y: AxisDialog per graph (axis_opts['panels']), a second Y slider on the right (ax_y2) for the
    last graph. 0.12.2: Stack gives each kind a panel; Title box and Edit legend in Text & axes.
  0.12.1: the readers tried on public test files (rohanisaac/spc with its reference tables: .spc, new and old format, identical;
    nzhagen/jcamp: 142 JCAMP files; spectrochempy_data: .spa, .spc; wojdyr/xylib, jcwang587/geddes, FAIRmat-NFDI: X-ray). Found and
    fixed: .spa y codes, .spc experiment table, JCAMP x glued to a compressed y, first spectrum of LINK files, .uxd rows.
  0.12.0: experiments.py (a tab per kind above Spectra / Analysis / Map, combined tabs on one x axis; all_traces follows it;
    each tab keeps axis_opts, annots, view, k_wls, cursor). other_formats.py: IR, Raman, XRD readers.
    spectra.vibrational_corrections: remove_spikes, to_absorbance, ATR, rubber_band, als_baseline, snip_baseline, strip_ka2.
  0.11.0: JASCO circular dichroism (cary_reader.read_jasco): .jws old (L~S: channels and points at byte 128, doubles x0, x1
    at 136, float32 data ending the file) and OLE (olefile; DataInfo: channels at 12, points at 20, x at 24, codes at 48;
    Y-Data), checked against their text exports; kinds 'cd' and 'ht'; Options.ht_limit masks CD by the HT channel.
  0.10.0: analysis.global_kinetics + GlobalKineticsDialog (variable projection; every rate order listed with its share of
    negative absorbance; SLOWEST_RATE: a rate at that limit is reported as a drift); points excluded from fits
    (k_excluded, draw_series excluded=, in time-unit-free x); spectra.inner_filter + InnerFilterDialog (trace.ife, ife_path);
    the window fits a laptop screen (fit_to_screen, two-row bars, combos sized to a minimum, notes wrapped).
  0.9.1: fitting.fit(fixed=...) and FitControls "fixed" (_fit_fixed: curve_fit on the free parameters, zeros in the
    covariance); spectra.anchor_baseline (mode 'anchors', Options.anchors / anchor_curve; toggle_anchor by clicks);
    the legend dragged through PlotCanvas.on_grab / on_drag / on_release, kept as axis_opts legend_xy (box shares).
  pKa fits: one "pKa" model in the fit bar with a number of pKa 1-4 (fitting.PKA_MODELS: pka, pka2, pka3, pka4 -
    the 3 and 4 as _pka_n, n + 1 form levels and n pKa, several starting spreads); whole-spectrum pKa up to 4.
  Text & axes: font (FontBox), sizes, frame, ticks, minor ticks, grid, decimal comma (CommaFormatter) - text_axes()
    after each Spectra / Kinetics draw; saved with the settings and sessions.
  Plot proportions (View menu): Automatic = Origin 0.81 (paper style 0.84); fill the area, or height / width 0.84 (paper), 0.75, 0.67, 0.56, 1, or typed
    (Custom...) - matplotlib set_box_aspect on each panel; saved as plot_aspect in the settings.
  Language: View > Language > Portugues (i18n.py: a dictionary over the widgets; plots and messages stay English).

Settings (theme, window position, recent files, the display options) are kept in the registry
(HKCU\Software\Xpectra, copied from HKCU\Software\SpectraViewer the first time; "UV viewer" kept its own under UVViewer); SPV_SETTINGS_FILE=file.ini moves them to a file
(the tests do this).
Log file: %APPDATA%\Xpectra\xpectra.log
