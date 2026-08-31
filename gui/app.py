#!/usr/bin/env python3
"""
Gas Study GUI — first-collision kinematics in a gas

A PyQt5 desktop application for configuring, running and displaying results from
the `gas_study` Garfield++ binary: electrons launched at a known energy and an
isotropic direction into a gas in a uniform field, tracked microscopically, with
every collision captured.

The three headline distributions are the distance to the first collision, the
energy at the first collision, and the direction after collisions.

Plots are drawn in interactive ROOT canvases (right-click to zoom, log scales,
statistics boxes), the same way the sibling THGEM/double-THGEM GUIs in this
workspace do.

Launch from anywhere:
    python3 projects/gas_studies/gui/app.py
"""

import csv
import json
import math
import os
import subprocess
import sys
import tempfile
from pathlib import Path

from PyQt5.QtCore import Qt, QThread, QTimer, pyqtSignal
from PyQt5.QtGui import QFont, QFontDatabase
from PyQt5.QtWidgets import (
    QApplication,
    QCheckBox,
    QComboBox,
    QDoubleSpinBox,
    QFileDialog,
    QFormLayout,
    QGroupBox,
    QHBoxLayout,
    QLabel,
    QLineEdit,
    QMainWindow,
    QMessageBox,
    QPlainTextEdit,
    QPushButton,
    QScrollArea,
    QSpinBox,
    QSplitter,
    QTableWidget,
    QTableWidgetItem,
    QTabWidget,
    QVBoxLayout,
    QWidget,
)

# ---------------------------------------------------------------------------
# Paths
# ---------------------------------------------------------------------------

SCRIPT_DIR       = Path(__file__).parent.resolve()                  # …/projects/gas_studies/gui/
PROJECT_DIR      = (SCRIPT_DIR / "..").resolve()                    # …/projects/gas_studies/
BINARY           = PROJECT_DIR / "build" / "gas_study"
GARFIELD_INSTALL = (PROJECT_DIR / "../../local/garfield").resolve()  # …/local/garfield/

# ROOT colour palettes offered by the plot tabs.  These are ROOT's own palettes
# (TColor::EColorPalette) because the maps are drawn in ROOT canvases.
_ROOT_PALETTE = {
    "Viridis":     112,
    "Bird":         57,
    "Cividis":     113,
    "Thermometer": 105,
    "Dark body":    53,
}

# Curve colours, cycled over the overlaid scan points.  Named rather than
# numeric so they survive a ROOT palette change.
_CURVE_COLORS = ["kBlack", "kRed", "kBlue", "kGreen", "kMagenta",
                 "kOrange", "kAzure", "kViolet", "kTeal", "kPink"]


def curve_color(i):
    """ROOT colour index for the i-th overlaid curve (lazy: needs PyROOT)."""
    import ROOT  # noqa: PLC0415
    name = _CURVE_COLORS[i % len(_CURVE_COLORS)]
    offset = {"kGreen": 2, "kAzure": 2, "kTeal": 2, "kPink": 2,
              "kOrange": 7, "kViolet": 1}.get(name, 0)
    return getattr(ROOT, name) + offset


# ---------------------------------------------------------------------------
# Number-list helpers
# ---------------------------------------------------------------------------

def parse_number_list(text: str) -> list:
    """Parse a comma/space separated list of numbers. Raises ValueError."""
    tokens = [t for t in text.replace(",", " ").split() if t]
    if not tokens:
        raise ValueError("the list is empty")
    return [float(t) for t in tokens]


def format_number_list(values) -> str:
    """Render a list of floats compactly, without trailing zeros."""
    out = []
    for v in values:
        s = f"{float(v):.6f}".rstrip("0").rstrip(".")
        out.append(s if s else "0")
    return ", ".join(out)


def log_space(lo: float, hi: float, n: int) -> list:
    """n log-spaced values from lo to hi inclusive."""
    if n < 2:
        return [lo]
    if lo <= 0 or hi <= 0:
        step = (hi - lo) / (n - 1)
        return [lo + i * step for i in range(n)]
    ratio = math.log(hi / lo) / (n - 1)
    return [lo * math.exp(i * ratio) for i in range(n)]


# ---------------------------------------------------------------------------
# Background simulation runner
# ---------------------------------------------------------------------------

class SimRunner(QThread):
    """Runs gas_study in a background thread and emits stdout line-by-line."""

    log_line = pyqtSignal(str)   # one stdout line
    finished = pyqtSignal(str)   # emits the run output directory on success
    failed   = pyqtSignal(str)   # emits an error message on failure
    stopped  = pyqtSignal()      # user asked to stop (not an error)

    # gas_study exit codes: 0 = clean, 2 = the run completed and wrote its output
    # but a self-check flagged something, anything else = a real error.
    EXIT_OK       = 0
    EXIT_WARNINGS = 2

    def __init__(self, config_dict: dict, out_dir: str, run_name: str = "",
                 extra_args=None, parent=None):
        super().__init__(parent)
        self._config     = config_dict
        self._out_dir    = out_dir
        self._run_name   = run_name          # passed as --run-name to the binary
        self._extra_args = list(extra_args or [])
        self._proc: subprocess.Popen | None = None
        self._stopped    = False
        self.exit_code   = None              # read by MainWindow after finished

    # ── public ──────────────────────────────────────────────────────────

    def stop(self):
        """Ask the subprocess to terminate (called from the main thread)."""
        self._stopped = True
        if self._proc and self._proc.poll() is None:
            self._proc.terminate()

    # ── private ─────────────────────────────────────────────────────────

    def run(self):
        try:
            with tempfile.NamedTemporaryFile(
                mode="w", suffix=".json", delete=False
            ) as tf:
                json.dump(self._config, tf, indent=2)
                tmp_cfg = tf.name
        except OSError as exc:
            self.failed.emit(f"Could not write temporary config: {exc}")
            return

        if not BINARY.exists():
            self.failed.emit(
                f"Binary not found: {BINARY}\n"
                "Build it first:\n"
                "  cmake -S . -B build -DCMAKE_BUILD_TYPE=Release ...\n"
                "  cmake --build build -j4")
            return

        cmd = [str(BINARY), "--config", tmp_cfg, "--out", self._out_dir]
        if self._run_name:
            cmd += ["--run-name", self._run_name]
        cmd += self._extra_args

        env = os.environ.copy()
        env["GARFIELD_INSTALL"] = str(GARFIELD_INSTALL)

        try:
            self._proc = subprocess.Popen(
                cmd,
                stdout=subprocess.PIPE,
                stderr=subprocess.STDOUT,
                text=True,
                bufsize=1,
                cwd=str(PROJECT_DIR),
                env=env,
            )
            for line in self._proc.stdout:
                self.log_line.emit(line.rstrip())
            self._proc.wait()
            ret = self._proc.returncode
        except Exception as exc:  # noqa: BLE001
            self.failed.emit(str(exc))
            return
        finally:
            try:
                os.unlink(tmp_cfg)
            except OSError:
                pass

        if self._stopped:
            self.stopped.emit()
            return
        self.exit_code = ret
        if ret not in (self.EXIT_OK, self.EXIT_WARNINGS):
            self.failed.emit(f"Binary exited with code {ret}")
            return
        if ret == self.EXIT_WARNINGS:
            # The run finished and wrote everything; only a self-check flagged
            # something.  Say so and carry on loading the results.
            self.log_line.emit(
                "\n[GUI] The run completed and wrote its output, but a self-check "
                "flagged something — see the WARNING above.")

        out_path = Path(self._out_dir)
        if self._run_name:
            run_dir = str(out_path / self._run_name)
        else:
            subdirs = sorted((p for p in out_path.glob("*__*") if p.is_dir()),
                             key=lambda p: p.stat().st_mtime)
            run_dir = str(subdirs[-1]) if subdirs else self._out_dir
        self.finished.emit(run_dir)


# ---------------------------------------------------------------------------
# Config panel (left side)
# ---------------------------------------------------------------------------

class ConfigPanel(QScrollArea):
    """Every knob in the JSON schema, laid out in one scrollable column."""

    def __init__(self, parent=None):
        super().__init__(parent)
        self.setWidgetResizable(True)
        inner = QWidget()
        self.setWidget(inner)
        root = QVBoxLayout(inner)
        root.setContentsMargins(8, 8, 8, 8)
        root.setSpacing(10)

        # ── Gas ──
        gb = QGroupBox("Gas")
        form = self._left_form_layout(gb)
        self.gas1 = QLineEdit("ar")
        self.gas1_frac = self._dspin(0.1, 100.0, 1.0, 2, 93.0)
        self.gas2 = QLineEdit("co2")
        self.gas2_frac_lbl = QLabel("7 %")
        self.temperature = self._dspin(1.0, 1000.0, 1.0, 2, 293.15)
        self.pressure = self._dspin(0.001, 100000.0, 10.0, 2, 750.06)
        self.pressure_bar_lbl = QLabel("1 bar")
        self.thermal_motion = QCheckBox("Thermal motion of the gas molecules")
        self.thermal_motion.setChecked(True)
        self.penning = QCheckBox("Penning transfer")
        self.max_e = self._dspin(1.0, 10000.0, 10.0, 1, 60.0)
        form.addRow("Gas 1", self.gas1)
        form.addRow("Gas 1 fraction [%]", self.gas1_frac)
        form.addRow("Gas 2", self.gas2)
        form.addRow("Gas 2 fraction", self.gas2_frac_lbl)
        form.addRow("Temperature [K]", self.temperature)
        form.addRow("Pressure [Torr]", self.pressure)
        form.addRow("", self.pressure_bar_lbl)
        form.addRow(self.thermal_motion)
        form.addRow(self.penning)
        form.addRow("Rate-table ceiling [eV]", self.max_e)
        _hint = QLabel("The ceiling sets the collision-rate table's energy grid.\n"
                       "Tighter = better resolved near the launch energies;\n"
                       "it is not a speed knob. Garfield raises it if exceeded.")
        _hint.setWordWrap(True)
        _hint.setStyleSheet("color: gray; font-size: 10px;")
        form.addRow("", _hint)
        root.addWidget(gb)

        # ── Source ──
        gb = QGroupBox("Source")
        form = self._left_form_layout(gb)
        self.energies = QLineEdit("0.5, 1, 2, 3")
        self.energies.setToolTip("Comma-separated launch energies in eV. One scan row each.")
        self.emission = QComboBox()
        self.emission.addItems(["isotropic", "forward_hemisphere", "along_field"])
        form.addRow("Launch energies [eV]", self.energies)
        form.addRow("Emission", self.emission)
        root.addWidget(gb)

        # ── Field scan ──
        gb = QGroupBox("Field scan")
        outer = QVBoxLayout(gb)
        form = QFormLayout()
        form.setLabelAlignment(Qt.AlignLeft)
        form.setFormAlignment(Qt.AlignLeft | Qt.AlignTop)
        self.fields = QLineEdit("0.1, 0.2, 0.5, 1, 2, 5, 10, 20, 50")
        self.fields.setToolTip("Comma-separated field magnitudes in kV/cm. One scan column each.")
        form.addRow("Fields [kV/cm]", self.fields)
        outer.addLayout(form)
        gen = QHBoxLayout()
        self.scan_lo = self._dspin(0.0, 1000.0, 0.1, 3, 0.1)
        self.scan_hi = self._dspin(0.0, 1000.0, 1.0, 3, 50.0)
        self.scan_n = self._spin(2, 60, 9)
        btn_gen = QPushButton("Generate log scan")
        btn_gen.clicked.connect(self._generate_log_scan)
        for w, lbl in ((self.scan_lo, "min"), (self.scan_hi, "max"), (self.scan_n, "N")):
            gen.addWidget(QLabel(lbl))
            gen.addWidget(w)
        gen.addWidget(btn_gen)
        outer.addLayout(gen)
        root.addWidget(gb)

        # ── Tracking volume ──
        gb = QGroupBox("Tracking volume")
        form = self._left_form_layout(gb)
        self.box_auto = QCheckBox("Size the box automatically from the mean free path")
        self.box_auto.setChecked(True)
        self.box_half = self._dspin(0.001, 100000.0, 1.0, 3, 0.0)
        self.box_factor = self._dspin(1.0, 500.0, 1.0, 2, 25.0)
        self.box_min = self._dspin(0.001, 10000.0, 1.0, 3, 10.0)
        form.addRow(self.box_auto)
        form.addRow("Box half-size [µm]", self.box_half)
        form.addRow("Auto: × mean free path", self.box_factor)
        form.addRow("Auto: floor [µm]", self.box_min)
        _hint = QLabel("The box only bounds the tracking — the gas is otherwise\n"
                       "unbounded. 25 × λ makes leaving before the first collision\n"
                       "a e⁻²⁵ event; 'left the box' in the log is the check.")
        _hint.setWordWrap(True)
        _hint.setStyleSheet("color: gray; font-size: 10px;")
        form.addRow("", _hint)
        root.addWidget(gb)

        # ── Simulation ──
        gb = QGroupBox("Simulation")
        form = self._left_form_layout(gb)
        self.n_primaries = self._spin(1, 100000000, 100000)
        self.n_collisions = self._spin(1, 10000, 10)
        self.tw_auto = QCheckBox("Derive the time window from the collision rate")
        self.tw_auto.setChecked(True)
        self.time_window = self._dspin(0.0, 1000.0, 0.01, 6, 0.0)
        self.tw_safety = self._dspin(1.0, 100.0, 0.5, 2, 3.0)
        self.rkn = QCheckBox("Runge-Kutta-Nyström stepping")
        self.seed = self._spin(0, 2000000000, 0)
        self.max_rows = self._spin(1000, 200000000, 2000000)
        form.addRow("Primaries per point", self.n_primaries)
        form.addRow("Collisions recorded / electron", self.n_collisions)
        form.addRow(self.tw_auto)
        form.addRow("Time window [ns]", self.time_window)
        form.addRow("Auto: safety factor", self.tw_safety)
        form.addRow(self.rkn)
        form.addRow("Random seed (0 = random)", self.seed)
        form.addRow("Max rows in collisions tree", self.max_rows)
        _hint = QLabel("The field is uniform and there is no magnetic field, so the\n"
                       "closed-form parabolic step is already exact — RKN only costs\n"
                       "time here.")
        _hint.setWordWrap(True)
        _hint.setStyleSheet("color: gray; font-size: 10px;")
        form.addRow("", _hint)
        root.addWidget(gb)

        # ── Analysis ──
        gb = QGroupBox("Analysis")
        form = self._left_form_layout(gb)
        self.ref_thickness = self._dspin(0.001, 1000000.0, 10.0, 3, 100.0)
        self.dist_auto = QCheckBox("Auto distance-histogram range (5 × λ)")
        self.dist_auto.setChecked(True)
        self.dist_max = self._dspin(0.0, 100000.0, 1.0, 3, 0.0)
        self.dist_bins = self._spin(2, 5000, 200)
        self.energy_bins = self._spin(2, 5000, 200)
        self.angle_bins = self._spin(2, 5000, 100)
        self.validate = QCheckBox("Zero-field mean-free-path validation")
        self.validate.setChecked(True)
        self.validate_n = self._spin(100, 10000000, 5000)
        self.validate_tol = self._dspin(0.1, 100.0, 0.5, 2, 5.0)
        form.addRow("Reference thickness [nm]", self.ref_thickness)
        form.addRow(self.dist_auto)
        form.addRow("Distance range [µm]", self.dist_max)
        form.addRow("Distance bins", self.dist_bins)
        form.addRow("Energy bins", self.energy_bins)
        form.addRow("Angle bins", self.angle_bins)
        form.addRow(self.validate)
        form.addRow("Validation primaries", self.validate_n)
        form.addRow("Validation tolerance [%]", self.validate_tol)
        root.addWidget(gb)

        # ── Output ──
        gb = QGroupBox("Output")
        form = self._left_form_layout(gb)
        row = QWidget()
        h = QHBoxLayout(row)
        h.setContentsMargins(0, 0, 0, 0)
        self.out_dir = QLineEdit(str(PROJECT_DIR / "results"))
        btn = QPushButton("Browse…")
        btn.clicked.connect(self._browse_out_dir)
        h.addWidget(self.out_dir)
        h.addWidget(btn)
        self.run_name = QLineEdit("")
        self.run_name.setPlaceholderText("auto (date + scan size)")
        form.addRow("Directory", row)
        form.addRow("Run name", self.run_name)
        root.addWidget(gb)

        root.addStretch(1)
        self._wire_widgets()
        self._update_derived_labels()

    # ── wiring ──────────────────────────────────────────────────────────

    def _wire_widgets(self):
        self.gas1_frac.valueChanged.connect(self._update_derived_labels)
        self.gas2.textChanged.connect(self._update_derived_labels)
        self.pressure.valueChanged.connect(self._update_derived_labels)
        self.box_auto.toggled.connect(self._update_enabled)
        self.tw_auto.toggled.connect(self._update_enabled)
        self.dist_auto.toggled.connect(self._update_enabled)
        self.validate.toggled.connect(self._update_enabled)
        self._update_enabled()

    def _update_enabled(self):
        self.box_half.setEnabled(not self.box_auto.isChecked())
        self.box_factor.setEnabled(self.box_auto.isChecked())
        self.box_min.setEnabled(self.box_auto.isChecked())
        self.time_window.setEnabled(not self.tw_auto.isChecked())
        self.tw_safety.setEnabled(self.tw_auto.isChecked())
        self.dist_max.setEnabled(not self.dist_auto.isChecked())
        self.validate_n.setEnabled(self.validate.isChecked())
        self.validate_tol.setEnabled(self.validate.isChecked())

    def _update_derived_labels(self):
        frac2 = 100.0 - self.gas1_frac.value()
        self.gas2_frac_lbl.setText(f"{frac2:g} %  ({self.gas2.text()})")
        self.pressure_bar_lbl.setText(f"{self.pressure.value() / 750.06158:.4g} bar")

    def _generate_log_scan(self):
        vals = log_space(self.scan_lo.value(), self.scan_hi.value(), self.scan_n.value())
        self.fields.setText(format_number_list([round(v, 4) for v in vals]))

    def _browse_out_dir(self):
        d = QFileDialog.getExistingDirectory(self, "Output directory", self.out_dir.text())
        if d:
            self.out_dir.setText(d)

    # ── static form helpers ─────────────────────────────────────────────

    @staticmethod
    def _dspin(lo: float, hi: float, step: float, dec: int, val: float) -> QDoubleSpinBox:
        s = QDoubleSpinBox()
        s.setRange(lo, hi)
        s.setSingleStep(step)
        s.setDecimals(dec)
        s.setValue(val)
        return s

    @staticmethod
    def _spin(lo: int, hi: int, val: int) -> QSpinBox:
        s = QSpinBox()
        s.setRange(lo, hi)
        s.setValue(val)
        return s

    @staticmethod
    def _left_form_layout(parent: QWidget) -> QFormLayout:
        f = QFormLayout(parent)
        f.setLabelAlignment(Qt.AlignLeft)
        f.setFormAlignment(Qt.AlignLeft | Qt.AlignTop)
        f.setFieldGrowthPolicy(QFormLayout.AllNonFixedFieldsGrow)
        return f

    # ── config round-trip ───────────────────────────────────────────────

    def to_config_dict(self) -> dict:
        energies = parse_number_list(self.energies.text())
        fields = parse_number_list(self.fields.text())
        if any(e <= 0 for e in energies):
            raise ValueError("launch energies must all be positive")
        if any(f < 0 for f in fields):
            raise ValueError("fields must all be >= 0")
        return {
            "gas": {
                "gas1": self.gas1.text().strip(),
                "gas1_fraction_pct": self.gas1_frac.value(),
                "gas2": self.gas2.text().strip(),
                "temperature_K": self.temperature.value(),
                "pressure_Torr": self.pressure.value(),
                "enable_thermal_motion": self.thermal_motion.isChecked(),
                "enable_penning": self.penning.isChecked(),
                "max_electron_energy_eV": self.max_e.value(),
            },
            "source": {
                "initial_energies_eV": energies,
                "emission": self.emission.currentText(),
            },
            "scan": {"field_kv_per_cm": fields},
            "volume": {
                "box_half_size_um": 0.0 if self.box_auto.isChecked() else self.box_half.value(),
                "box_mfp_factor": self.box_factor.value(),
                "box_min_half_size_um": self.box_min.value(),
            },
            "simulation": {
                "n_primaries": self.n_primaries.value(),
                "collisions_per_electron": self.n_collisions.value(),
                "time_window_ns": 0.0 if self.tw_auto.isChecked() else self.time_window.value(),
                "time_window_safety": self.tw_safety.value(),
                "enable_rkn_steps": self.rkn.isChecked(),
                "random_seed": self.seed.value(),
                "max_collision_rows": self.max_rows.value(),
            },
            "analysis": {
                "reference_thickness_nm": self.ref_thickness.value(),
                "distance_hist_max_um": 0.0 if self.dist_auto.isChecked() else self.dist_max.value(),
                "distance_hist_bins": self.dist_bins.value(),
                "energy_hist_bins": self.energy_bins.value(),
                "angle_hist_bins": self.angle_bins.value(),
                "validate_mean_free_path": self.validate.isChecked(),
                "validation_primaries": self.validate_n.value(),
                "validation_tolerance_pct": self.validate_tol.value(),
            },
        }

    def load_from_dict(self, d: dict):
        g = d.get("gas", {})
        self.gas1.setText(str(g.get("gas1", "ar")))
        self.gas1_frac.setValue(float(g.get("gas1_fraction_pct", 93.0)))
        self.gas2.setText(str(g.get("gas2", "co2")))
        self.temperature.setValue(float(g.get("temperature_K", 293.15)))
        self.pressure.setValue(float(g.get("pressure_Torr", 750.06)))
        self.thermal_motion.setChecked(bool(g.get("enable_thermal_motion", True)))
        self.penning.setChecked(bool(g.get("enable_penning", False)))
        self.max_e.setValue(float(g.get("max_electron_energy_eV", 60.0)))

        s = d.get("source", {})
        self.energies.setText(format_number_list(s.get("initial_energies_eV", [0.5, 1, 2, 3])))
        idx = self.emission.findText(str(s.get("emission", "isotropic")))
        self.emission.setCurrentIndex(max(0, idx))

        self.fields.setText(format_number_list(
            d.get("scan", {}).get("field_kv_per_cm", [0.1, 1, 10, 50])))

        v = d.get("volume", {})
        half = float(v.get("box_half_size_um", 0.0))
        self.box_auto.setChecked(half <= 0.0)
        self.box_half.setValue(half)
        self.box_factor.setValue(float(v.get("box_mfp_factor", 25.0)))
        self.box_min.setValue(float(v.get("box_min_half_size_um", 10.0)))

        sim = d.get("simulation", {})
        self.n_primaries.setValue(int(sim.get("n_primaries", 100000)))
        self.n_collisions.setValue(int(sim.get("collisions_per_electron", 10)))
        tw = float(sim.get("time_window_ns", 0.0))
        self.tw_auto.setChecked(tw <= 0.0)
        self.time_window.setValue(tw)
        self.tw_safety.setValue(float(sim.get("time_window_safety", 3.0)))
        self.rkn.setChecked(bool(sim.get("enable_rkn_steps", False)))
        self.seed.setValue(int(sim.get("random_seed", 0)))
        self.max_rows.setValue(int(sim.get("max_collision_rows", 2000000)))

        a = d.get("analysis", {})
        self.ref_thickness.setValue(float(a.get("reference_thickness_nm", 100.0)))
        dm = float(a.get("distance_hist_max_um", 0.0))
        self.dist_auto.setChecked(dm <= 0.0)
        self.dist_max.setValue(dm)
        self.dist_bins.setValue(int(a.get("distance_hist_bins", 200)))
        self.energy_bins.setValue(int(a.get("energy_hist_bins", 200)))
        self.angle_bins.setValue(int(a.get("angle_hist_bins", 100)))
        self.validate.setChecked(bool(a.get("validate_mean_free_path", True)))
        self.validate_n.setValue(int(a.get("validation_primaries", 5000)))
        self.validate_tol.setValue(float(a.get("validation_tolerance_pct", 5.0)))

        self._update_enabled()
        self._update_derived_labels()


# ---------------------------------------------------------------------------
# Results panel (right side)
# ---------------------------------------------------------------------------

class ResultsPanel(QTabWidget):
    """Log, the three headline distributions, the scan summary and the raw table.

    Plots are drawn into interactive ROOT canvases (separate windows), so they
    keep ROOT's zoom, log scales and statistics boxes.
    """

    request_cross_sections = pyqtSignal()

    def __init__(self, parent=None):
        super().__init__(parent)
        self._run_dir = None
        self._root_path = None
        self._summary = []          # list of dicts, one per scan point
        self._run_config = {}
        self._objects = []          # keeps ROOT objects alive
        self._canvas_dispatchers = {}
        self._dist_canvas = None
        self._dir_canvas = None
        self._scan_canvas = None
        self._xsec_canvas = None
        self._cross_sections_csv = None

        # ── Log ──
        self.log = QPlainTextEdit()
        self.log.setReadOnly(True)
        self.log.setMaximumBlockCount(20000)
        mono = QFontDatabase.systemFont(QFontDatabase.FixedFont)
        mono.setPointSize(max(9, mono.pointSize() - 1))
        self.log.setFont(mono)
        self.addTab(self.log, "Log")

        # ── First collision ──
        self.addTab(self._build_distribution_tab(), "First collision")
        # ── Directions ──
        self.addTab(self._build_direction_tab(), "Directions")
        # ── Scan summary ──
        self.addTab(self._build_scan_tab(), "Scan summary")
        # ── Table ──
        self.addTab(self._build_table_tab(), "Table")
        # ── Cross sections ──
        self.addTab(self._build_xsec_tab(), "Cross sections")

        # Keep the ROOT canvas windows responsive while Qt runs its own loop.
        self._root_timer = QTimer(self)
        self._root_timer.setInterval(50)
        self._root_timer.timeout.connect(self._process_root_events)
        self._root_timer.start()

    # ── tab construction ────────────────────────────────────────────────

    def _selector_row(self, prefix):
        """Mode + value combos shared by the plot tabs."""
        w = QWidget()
        h = QHBoxLayout(w)
        h.setContentsMargins(0, 0, 0, 0)
        mode = QComboBox()
        mode.addItems(["Overlay fields (fixed launch energy)",
                       "Overlay launch energies (fixed field)"])
        value = QComboBox()
        h.addWidget(QLabel("Overlay:"))
        h.addWidget(mode, 2)
        h.addWidget(QLabel("Fixed:"))
        h.addWidget(value, 1)
        setattr(self, f"{prefix}_mode", mode)
        setattr(self, f"{prefix}_value", value)
        mode.currentIndexChanged.connect(lambda _i, p=prefix: self._refill_values(p))
        return w

    def _build_distribution_tab(self):
        w = QWidget()
        v = QVBoxLayout(w)
        intro = QLabel(
            "<b>Distance to the first collision</b> and <b>energy at the first "
            "collision</b>.<br>The vertical line marks the reference thickness "
            "(100 nm by default): the fraction of the distance histogram left of "
            "it is the fraction of electrons that collide within that thickness.")
        intro.setWordWrap(True)
        v.addWidget(intro)
        v.addWidget(self._selector_row("dist"))
        opts = QHBoxLayout()
        self.dist_norm = QCheckBox("Normalise to unit area")
        self.dist_norm.setChecked(True)
        self.dist_logy = QCheckBox("Log y")
        self.dist_logy.setChecked(True)
        self.dist_zoom = QCheckBox("Zoom the distance axis to 10 × reference thickness")
        opts.addWidget(self.dist_norm)
        opts.addWidget(self.dist_logy)
        opts.addWidget(self.dist_zoom)
        opts.addStretch(1)
        v.addLayout(opts)
        btn = QPushButton("Draw distance + energy distributions")
        btn.clicked.connect(self._draw_distributions)
        v.addWidget(btn)
        self.dist_info = QLabel("Run a simulation, or load a run, to plot.")
        self.dist_info.setWordWrap(True)
        self.dist_info.setStyleSheet("color: gray;")
        v.addWidget(self.dist_info)
        v.addStretch(1)
        return w

    def _build_direction_tab(self):
        w = QWidget()
        v = QVBoxLayout(w)
        intro = QLabel(
            "<b>Direction after collisions.</b> cos&theta;<sub>z</sub> is measured "
            "against the field axis; the scattering angle &chi; is between the "
            "direction just before and just after the collision — the 'before' "
            "direction is reconstructed from Garfield's equation of motion, since "
            "the handle only reports the direction at the start of the free "
            "flight.<br>The launch-direction panel is the isotropy check: it must "
            "be flat.")
        intro.setWordWrap(True)
        v.addWidget(intro)
        v.addWidget(self._selector_row("dir"))
        opts = QHBoxLayout()
        self.dir_scope = QComboBox()
        self.dir_scope.addItems(["First collision only", "All recorded collisions"])
        self.dir_norm = QCheckBox("Normalise to unit area")
        self.dir_norm.setChecked(True)
        opts.addWidget(QLabel("Scope:"))
        opts.addWidget(self.dir_scope)
        opts.addWidget(self.dir_norm)
        opts.addStretch(1)
        v.addLayout(opts)
        btn = QPushButton("Draw direction distributions")
        btn.clicked.connect(self._draw_directions)
        v.addWidget(btn)
        self.dir_info = QLabel("Run a simulation, or load a run, to plot.")
        self.dir_info.setWordWrap(True)
        self.dir_info.setStyleSheet("color: gray;")
        v.addWidget(self.dir_info)
        v.addStretch(1)
        return w

    def _build_scan_tab(self):
        w = QWidget()
        v = QVBoxLayout(w)
        intro = QLabel(
            "<b>The scan.</b> Six summary quantities against the field, one curve "
            "per launch energy. The &lt;r&gt;/&lambda; panel shows how far the "
            "field pulls the first collision in: the electron gains energy during "
            "its free flight, the cross section grows with energy over this range, "
            "so it collides sooner than a fixed-energy electron would.")
        intro.setWordWrap(True)
        v.addWidget(intro)
        opts = QHBoxLayout()
        self.scan_logx = QCheckBox("Log x (field)")
        self.scan_logx.setChecked(True)
        opts.addWidget(self.scan_logx)
        opts.addStretch(1)
        v.addLayout(opts)
        btn = QPushButton("Draw scan summary")
        btn.clicked.connect(self._draw_scan)
        v.addWidget(btn)
        self.scan_info = QLabel("Run a simulation, or load a run, to plot.")
        self.scan_info.setWordWrap(True)
        self.scan_info.setStyleSheet("color: gray;")
        v.addWidget(self.scan_info)
        v.addStretch(1)
        return w

    def _build_table_tab(self):
        w = QWidget()
        v = QVBoxLayout(w)
        self.table = QTableWidget()
        self.table.setAlternatingRowColors(True)
        v.addWidget(self.table)
        row = QHBoxLayout()
        btn = QPushButton("Export summary as CSV…")
        btn.clicked.connect(self._export_summary)
        row.addWidget(btn)
        row.addStretch(1)
        v.addLayout(row)
        return w

    def _build_xsec_tab(self):
        w = QWidget()
        v = QVBoxLayout(w)
        intro = QLabel(
            "<b>The gas itself.</b> Total electron collision rate, mean free path "
            "and total cross section against energy, straight out of the Magboltz "
            "database for the configured mixture. The mean free path here is the "
            "yardstick every measured first-collision distance is checked against.")
        intro.setWordWrap(True)
        v.addWidget(intro)
        btn = QPushButton("Compute / refresh cross sections for the current gas")
        btn.clicked.connect(self.request_cross_sections.emit)
        v.addWidget(btn)
        btn2 = QPushButton("Draw")
        btn2.clicked.connect(self._draw_cross_sections)
        v.addWidget(btn2)
        self.xsec_info = QLabel("Not computed yet.")
        self.xsec_info.setWordWrap(True)
        self.xsec_info.setStyleSheet("color: gray;")
        v.addWidget(self.xsec_info)
        v.addStretch(1)
        return w

    # ── log ─────────────────────────────────────────────────────────────

    def append_log(self, line: str):
        self.log.appendPlainText(line)

    def clear_log(self):
        self.log.clear()

    # ── loading a run ───────────────────────────────────────────────────

    def load_run(self, run_dir: str):
        self._run_dir = Path(run_dir)
        self._root_path = self._run_dir / "gas_study.root"
        self._summary = []
        cfg_path = self._run_dir / "run_config.json"
        if cfg_path.exists():
            try:
                self._run_config = json.loads(cfg_path.read_text())
            except (OSError, ValueError):
                self._run_config = {}

        csv_path = self._run_dir / "summary.csv"
        if csv_path.exists():
            with open(csv_path) as f:
                rows = [r for r in f if not r.startswith("#")]
            reader = csv.DictReader(rows)
            for r in reader:
                rec = {}
                for k, val in r.items():
                    if k is None:
                        continue
                    try:
                        rec[k] = float(val)
                    except (TypeError, ValueError):
                        rec[k] = val
                self._summary.append(rec)
        self._populate_table()
        for prefix in ("dist", "dir"):
            self._refill_values(prefix)
        info = (f"{len(self._summary)} scan point(s) loaded from {self._run_dir.name}"
                if self._summary else "No summary.csv found in this run.")
        for lbl in (self.dist_info, self.dir_info, self.scan_info):
            lbl.setText(info)

        xsec = self._run_dir / "cross_sections.csv"
        if xsec.exists():
            self._cross_sections_csv = xsec
            self.xsec_info.setText(f"Loaded {xsec}")

    def load_cross_sections(self, run_dir: str):
        p = Path(run_dir) / "cross_sections.csv"
        if p.exists():
            self._cross_sections_csv = p
            self.xsec_info.setText(f"Loaded {p}")
            self._draw_cross_sections()
        else:
            self.xsec_info.setText(f"cross_sections.csv not found in {run_dir}")

    def _populate_table(self):
        if not self._summary:
            self.table.setRowCount(0)
            self.table.setColumnCount(0)
            return
        cols = list(self._summary[0].keys())
        self.table.setColumnCount(len(cols))
        self.table.setRowCount(len(self._summary))
        self.table.setHorizontalHeaderLabels(cols)
        for i, rec in enumerate(self._summary):
            for j, c in enumerate(cols):
                v = rec[c]
                txt = f"{v:.6g}" if isinstance(v, float) else str(v)
                self.table.setItem(i, j, QTableWidgetItem(txt))
        self.table.resizeColumnsToContents()

    def _export_summary(self):
        if not self._summary:
            QMessageBox.information(self, "Export", "Nothing to export yet.")
            return
        path, _ = QFileDialog.getSaveFileName(
            self, "Export summary", str(PROJECT_DIR / "summary.csv"), "CSV files (*.csv)")
        if not path:
            return
        cols = list(self._summary[0].keys())
        with open(path, "w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=cols)
            w.writeheader()
            w.writerows(self._summary)
        QMessageBox.information(self, "Export", f"Written to {path}")

    # ── scan-point selection ────────────────────────────────────────────

    def _refill_values(self, prefix):
        combo = getattr(self, f"{prefix}_value", None)
        mode = getattr(self, f"{prefix}_mode", None)
        if combo is None or mode is None:
            return
        combo.blockSignals(True)
        combo.clear()
        if self._summary:
            key = "e0_eV" if mode.currentIndex() == 0 else "field_kvcm"
            unit = "eV" if mode.currentIndex() == 0 else "kV/cm"
            vals = sorted({rec[key] for rec in self._summary})
            for v in vals:
                combo.addItem(f"{v:g} {unit}", v)
        combo.blockSignals(False)

    def _selected_points(self, prefix):
        """The scan points to overlay, in the order they should be drawn."""
        combo = getattr(self, f"{prefix}_value")
        mode = getattr(self, f"{prefix}_mode")
        if not self._summary or combo.currentIndex() < 0:
            return []
        fixed_key = "e0_eV" if mode.currentIndex() == 0 else "field_kvcm"
        vary_key = "field_kvcm" if mode.currentIndex() == 0 else "e0_eV"
        vary_unit = "kV/cm" if mode.currentIndex() == 0 else "eV"
        fixed_val = combo.currentData()
        pts = [r for r in self._summary if r[fixed_key] == fixed_val]
        pts.sort(key=lambda r: r[vary_key])
        for r in pts:
            r["_label"] = f"{r[vary_key]:g} {vary_unit}"
        return pts

    def _point_dir_name(self, rec):
        """Reproduce the binary's point directory name from a summary row."""
        def safe(v):
            s = f"{v:.4f}".rstrip("0").rstrip(".")
            if not s:
                s = "0"
            return s.replace(".", "p").replace("-", "m")
        return (f"point_{int(rec['point']):02d}"
                f"__E{safe(rec['e0_eV'])}eV__F{safe(rec['field_kvcm'])}kVcm")

    # ── ROOT canvas plumbing (ported from projects/double_THGEM/gui/app.py) ──

    def _ensure_canvas(self, attr, name, title, w, h):
        """Return a live ROOT TCanvas stored on ``self.<attr>``, creating it if needed.

        Robust to the user closing the window: each canvas's ``Closed()`` signal nulls
        ``self.<attr>`` (via a kept-alive TPyDispatcher), and pending close events are
        flushed first, so a stale dead-window canvas is never reused — which on macOS
        otherwise draws to a freed Cocoa drawable and hard-crashes the process.
        """
        import ROOT  # noqa: PLC0415
        ROOT.gSystem.ProcessEvents()
        canvas = getattr(self, attr)
        if canvas is not None:
            return canvas
        canvas = ROOT.TCanvas(name, title, w, h)
        disp = ROOT.TPyDispatcher(lambda a=attr: setattr(self, a, None))
        canvas.Connect("Closed()", "TPyDispatcher", disp, "Dispatch()")
        self._canvas_dispatchers[attr] = disp
        setattr(self, attr, canvas)
        return canvas

    def shutdown(self):
        """Tear down the ROOT canvases before Python finalises.

        A canvas still alive at exit is destroyed by ROOT's own
        ``EndOfProcessCleanups``, which emits ``Closed()`` and calls back into the
        TPyDispatcher lambda — by then there is no interpreter left to run it in,
        and the process segfaults on the way out.  Disconnecting the signal first,
        then dropping every reference, keeps the shutdown quiet.  (This is the
        mirror of the macOS crash ``_ensure_canvas`` guards against: there the
        danger is reusing a dead canvas, here it is outliving the interpreter.)
        """
        self._root_timer.stop()
        try:
            import ROOT  # noqa: PLC0415
            for attr in ("_dist_canvas", "_dir_canvas", "_scan_canvas", "_xsec_canvas"):
                canvas = getattr(self, attr, None)
                if canvas is None:
                    continue
                try:
                    canvas.Disconnect("Closed()")
                except Exception:  # noqa: BLE001
                    pass
                setattr(self, attr, None)
            self._canvas_dispatchers.clear()
            self._objects.clear()
            ROOT.gROOT.GetListOfCanvases().Delete()
        except Exception:  # noqa: BLE001
            pass

    def _process_root_events(self):
        """Keep the ROOT TCanvas windows responsive while Qt runs."""
        try:
            import ROOT  # noqa: PLC0415
            ROOT.gSystem.ProcessEvents()
        except Exception:  # noqa: BLE001
            pass

    def _open_root_file(self):
        import ROOT  # noqa: PLC0415
        if not self._root_path or not Path(self._root_path).exists():
            QMessageBox.warning(self, "No data", "No gas_study.root loaded yet.")
            return None
        f = ROOT.TFile.Open(str(self._root_path))
        if not f or f.IsZombie():
            QMessageBox.warning(self, "No data", f"Could not open {self._root_path}")
            return None
        return f

    @staticmethod
    def _clone_hist(f, dirname, histname):
        """Detached clone of one histogram, or None."""
        import ROOT  # noqa: PLC0415
        d = f.Get(dirname)
        if not d:
            return None
        h = d.Get(histname)
        if not h:
            return None
        ROOT.TH1.AddDirectory(False)
        return h.Clone(f"{dirname}_{histname}_clone")

    # ── drawing ─────────────────────────────────────────────────────────

    def _overlay(self, pad, f, points, histname, *, normalise, logy,
                 xmax=None, vline=None, title=None):
        """Overlay one histogram name across the selected scan points on `pad`.

        Every scan point shares one set of axes (the binary resolves them once for
        the whole run), so the curves are directly comparable.  The visible x range
        is then trimmed to where the curves actually have content — a shared axis
        wide enough for a 0.5 eV electron leaves a 3 eV one in the first few
        percent of it otherwise.
        """
        import ROOT  # noqa: PLC0415
        pad.cd()
        pad.SetLogy(1 if logy else 0)
        leg = ROOT.TLegend(0.63, 0.68, 0.89, 0.89)
        leg.SetBorderSize(0)
        leg.SetFillStyle(0)
        leg.SetTextSize(0.035)

        hists = []
        for i, rec in enumerate(points):
            h = self._clone_hist(f, self._point_dir_name(rec), histname)
            if h is None:
                continue
            if normalise and h.Integral() > 0:
                h.Scale(1.0 / h.Integral())
            h.SetLineColor(curve_color(i))
            h.SetLineWidth(2)
            h.SetStats(False)
            if title:
                h.SetTitle(title)
            hists.append((h, rec))
        if not hists:
            return 0

        # y range: from the smallest positive bin content actually drawn, so a log
        # plot does not waste half its height on empty decades.
        ymax = max(h.GetMaximum() for h, _ in hists)
        ymin = min((h.GetBinContent(b)
                    for h, _ in hists
                    for b in range(1, h.GetNbinsX() + 1)
                    if h.GetBinContent(b) > 0), default=0.0)

        # x range: the furthest bin where any curve still carries 1e-4 of its peak.
        if xmax is None:
            xhi = 0.0
            for h, _ in hists:
                thr = h.GetMaximum() * 1e-4
                for b in range(h.GetNbinsX(), 0, -1):
                    if h.GetBinContent(b) > thr:
                        xhi = max(xhi, h.GetXaxis().GetBinUpEdge(b))
                        break
            if xhi > 0:
                xmax = xhi * 1.05
        if vline is not None and xmax is not None:
            xmax = max(xmax, vline * 1.1)   # always keep the reference line in view

        for i, (h, rec) in enumerate(hists):
            if xmax is not None:
                h.GetXaxis().SetRangeUser(h.GetXaxis().GetXmin(), xmax)
            if ymax > 0:
                h.SetMaximum(ymax * (12.0 if logy else 1.35))
                if logy and ymin > 0:
                    h.SetMinimum(ymin * 0.5)
            h.Draw("HIST" if i == 0 else "HIST SAME")
            leg.AddEntry(h, rec["_label"], "l")
            self._objects.append(h)
        leg.Draw()
        self._objects.append(leg)

        if vline is not None and vline > 0:
            pad.Update()   # so GetUymin/GetUymax reflect the drawn frame
            ylo = 10 ** pad.GetUymin() if logy else pad.GetUymin()
            yhi = 10 ** pad.GetUymax() if logy else pad.GetUymax()
            line = ROOT.TLine(vline, ylo, vline, yhi)
            line.SetLineColor(ROOT.kGray + 2)
            line.SetLineStyle(2)
            line.SetLineWidth(2)
            line.Draw()
            self._objects.append(line)
        pad.Modified()
        pad.Update()
        return len(hists)

    def _reference_thickness_nm(self):
        return float(self._run_config.get("analysis", {})
                     .get("reference_thickness_nm", 100.0))

    def _draw_distributions(self):
        points = self._selected_points("dist")
        if not points:
            QMessageBox.information(self, "No data", "No scan points selected.")
            return
        f = self._open_root_file()
        if f is None:
            return
        try:
            import ROOT  # noqa: PLC0415
            ROOT.gROOT.SetBatch(False)
            ROOT.gStyle.SetOptStat(0)
            self._objects.clear()
            c = self._ensure_canvas("_dist_canvas", "gas_first_collision",
                                    "First collision", 1300, 620)
            c.Clear()
            c.Divide(2, 1)
            ref_nm = self._reference_thickness_nm()
            zoom = self.dist_zoom.isChecked()
            norm = self.dist_norm.isChecked()
            logy = self.dist_logy.isChecked()

            if zoom:
                n1 = self._overlay(c.cd(1), f, points, "h_r_first_nm",
                                   normalise=norm, logy=logy,
                                   xmax=10.0 * ref_nm, vline=ref_nm,
                                   title="Distance to the first collision;"
                                         "distance [nm];probability" if norm else None)
            else:
                n1 = self._overlay(c.cd(1), f, points, "h_r_first",
                                   normalise=norm, logy=logy,
                                   vline=ref_nm * 1e-3,
                                   title="Distance to the first collision;"
                                         "distance [#mum];probability" if norm else None)
            n2 = self._overlay(c.cd(2), f, points, "h_e_first",
                               normalise=norm, logy=logy,
                               title="Energy at the first collision;"
                                     "energy [eV];probability" if norm else None)
            c.Modified()
            c.Update()
            if n1 == 0 and n2 == 0:
                self.dist_info.setText("No histograms found for the selected points.")
            else:
                self.dist_info.setText(
                    f"Drew {len(points)} curve(s). Reference thickness {ref_nm:g} nm "
                    "(dashed line).")
        finally:
            f.Close()

    def _draw_directions(self):
        points = self._selected_points("dir")
        if not points:
            QMessageBox.information(self, "No data", "No scan points selected.")
            return
        f = self._open_root_file()
        if f is None:
            return
        try:
            import ROOT  # noqa: PLC0415
            ROOT.gROOT.SetBatch(False)
            ROOT.gStyle.SetOptStat(0)
            self._objects.clear()
            c = self._ensure_canvas("_dir_canvas", "gas_directions",
                                    "Direction after collisions", 1300, 900)
            c.Clear()
            c.Divide(2, 2)
            norm = self.dir_norm.isChecked()
            first_only = self.dir_scope.currentIndex() == 0
            cos_name = "h_costheta_after" if first_only else "h_costheta_after_all"
            chi_name = "h_chi" if first_only else "h_chi_all"
            scope = "first collision" if first_only else "all recorded collisions"

            self._overlay(c.cd(1), f, points, cos_name, normalise=norm, logy=False,
                          title=f"cos#theta_{{z}} after the collision ({scope});"
                                "cos#theta_{z};probability")
            self._overlay(c.cd(2), f, points, chi_name, normalise=norm, logy=False,
                          title=f"Scattering angle ({scope});#chi [deg];probability")
            self._overlay(c.cd(3), f, points, "h_e_after", normalise=norm, logy=True,
                          title="Energy after the first collision;energy [eV];probability")
            self._overlay(c.cd(4), f, points, "h_costheta_launch", normalise=norm,
                          logy=False,
                          title="Launch direction (isotropy check - must be flat);"
                                "cos#theta_{z};probability")
            c.Modified()
            c.Update()
            self.dir_info.setText(f"Drew {len(points)} curve(s), scope: {scope}.")
        finally:
            f.Close()

    def _draw_scan(self):
        if not self._summary:
            QMessageBox.information(self, "No data", "No summary loaded.")
            return
        import ROOT  # noqa: PLC0415
        ROOT.gROOT.SetBatch(False)
        ROOT.gStyle.SetOptStat(0)
        self._objects.clear()
        c = self._ensure_canvas("_scan_canvas", "gas_scan", "Scan summary", 1500, 900)
        c.Clear()
        c.Divide(3, 2)
        ref_nm = self._reference_thickness_nm()

        panels = [
            ("r_first_mean_um", None,
             "Mean distance to the first collision", "#LTr_{first}#GT [#mum]", True),
            ("r_first_mean_um", "lambda_analytic_um",
             "Field pull-in", "#LTr_{first}#GT / #lambda(E_{0})", False),
            ("e_first_mean_eV", None,
             "Mean energy at the first collision", "#LTE_{first}#GT [eV]", False),
            ("frac_within_ref", None,
             f"Collide within {ref_nm:g} nm", "fraction", False),
            ("cos_theta_after_mean", None,
             "Mean cos#theta_{z} after the first collision", "mean cos#theta_{z}", False),
            ("chi_mean_deg", None,
             "Mean scattering angle", "#LT#chi#GT [deg]", False),
        ]
        energies = sorted({r["e0_eV"] for r in self._summary})
        logx = self.scan_logx.isChecked()

        for ipad, (key, denom, title, ytitle, logy) in enumerate(panels, start=1):
            pad = c.cd(ipad)
            # A log x axis cannot show a zero field; drop those points on this panel.
            pad.SetLogx(1 if logx else 0)
            pad.SetLogy(1 if logy else 0)
            pad.SetGridx()
            pad.SetGridy()
            pad.SetLeftMargin(0.16)
            pad.SetBottomMargin(0.14)
            leg = ROOT.TLegend(0.62, 0.68, 0.90, 0.90)
            leg.SetBorderSize(0)
            leg.SetFillStyle(0)
            leg.SetTextSize(0.045)
            mg = ROOT.TMultiGraph()
            mg.SetTitle(f"{title};E-field [kV/cm];{ytitle}")
            any_pt = False
            for i, e0 in enumerate(energies):
                rows = sorted((r for r in self._summary if r["e0_eV"] == e0),
                              key=lambda r: r["field_kvcm"])
                xs, ys = [], []
                for r in rows:
                    x = r["field_kvcm"]
                    if logx and x <= 0:
                        continue
                    d = r.get(denom, 0.0) if denom else 1.0
                    if denom and not d:
                        continue
                    xs.append(x)
                    ys.append(r[key] / d)
                if not xs:
                    continue
                g = ROOT.TGraph(len(xs), array_d(xs), array_d(ys))
                g.SetLineColor(curve_color(i))
                g.SetMarkerColor(curve_color(i))
                g.SetMarkerStyle(20 + (i % 6))
                g.SetLineWidth(2)
                mg.Add(g, "LP")
                leg.AddEntry(g, f"E_{{0}} = {e0:g} eV", "lp")
                self._objects.append(g)
                any_pt = True
            if not any_pt:
                continue
            mg.Draw("A")
            # Six pads on one canvas: ROOT's default axis text is sized relative to
            # the pad, so on a 3x2 divide the y title is large enough to be pushed
            # outside the frame and clipped down to its last glyph.
            for axis, title in ((mg.GetXaxis(), "E-field [kV/cm]"), (mg.GetYaxis(), ytitle)):
                axis.SetTitle(title)
                axis.SetTitleSize(0.045)
                axis.SetLabelSize(0.038)
            mg.GetYaxis().SetTitleOffset(1.45)
            mg.GetXaxis().SetTitleOffset(1.15)
            leg.Draw()
            self._objects.extend([mg, leg])
            pad.Modified()
            pad.Update()
        c.Modified()
        c.Update()
        dropped = any(r["field_kvcm"] <= 0 for r in self._summary) and logx
        self.scan_info.setText(
            f"{len(self._summary)} scan point(s), {len(energies)} launch energ"
            f"{'y' if len(energies) == 1 else 'ies'}."
            + ("  Zero-field points are hidden by the log x axis." if dropped else ""))

    def _draw_cross_sections(self):
        if not self._cross_sections_csv or not Path(self._cross_sections_csv).exists():
            QMessageBox.information(
                self, "No data",
                "Compute the cross sections first — the button above runs the "
                "binary with --dump-cross-sections for the gas in the config panel.")
            return
        import ROOT  # noqa: PLC0415
        ROOT.gROOT.SetBatch(False)
        ROOT.gStyle.SetOptStat(0)
        self._objects.clear()
        rows = []
        with open(self._cross_sections_csv) as f:
            for r in csv.DictReader(f):
                rows.append({k: float(v) for k, v in r.items() if k})
        if not rows:
            return
        c = self._ensure_canvas("_xsec_canvas", "gas_xsec",
                                "Gas cross sections", 1400, 500)
        c.Clear()
        c.Divide(3, 1)
        e = [r["energy_eV"] for r in rows]
        panels = [
            ("collision_rate_per_ns", "Total collision rate", "rate [ns^{-1}]"),
            ("mean_free_path_um", "Mean free path", "#lambda [#mum]"),
            ("sigma_total_cm2", "Total cross section", "#sigma [cm^{2}]"),
        ]
        for ipad, (key, title, ytitle) in enumerate(panels, start=1):
            pad = c.cd(ipad)
            pad.SetLogx()
            pad.SetLogy()
            pad.SetGridx()
            pad.SetGridy()
            ys = [r[key] for r in rows]
            pairs = [(x, y) for x, y in zip(e, ys) if y > 0]
            if not pairs:
                continue
            g = ROOT.TGraph(len(pairs), array_d([p[0] for p in pairs]),
                            array_d([p[1] for p in pairs]))
            g.SetTitle(f"{title};electron energy [eV];{ytitle}")
            g.SetLineWidth(2)
            g.SetLineColor(ROOT.kAzure + 2)
            g.Draw("AL")
            self._objects.append(g)
            pad.Modified()
            pad.Update()
        c.Modified()
        c.Update()
        self.xsec_info.setText(f"{len(rows)} energy points from {self._cross_sections_csv}")


def array_d(values):
    """A ROOT-compatible double buffer from a Python sequence."""
    import array
    return array.array("d", [float(v) for v in values])


# ---------------------------------------------------------------------------
# Main window
# ---------------------------------------------------------------------------

class MainWindow(QMainWindow):

    def __init__(self):
        super().__init__()
        self.setWindowTitle("Gas Study — first-collision kinematics (Garfield++)")
        self.resize(1500, 950)

        self.config_panel = ConfigPanel()
        self.results = ResultsPanel()
        self.results.request_cross_sections.connect(self._on_cross_sections)

        splitter = QSplitter(Qt.Horizontal)
        splitter.addWidget(self.config_panel)
        splitter.addWidget(self.results)
        splitter.setStretchFactor(0, 0)
        splitter.setStretchFactor(1, 1)
        splitter.setSizes([470, 1030])
        self.setCentralWidget(splitter)

        tb = self.addToolBar("Run")
        tb.setMovable(False)
        self.btn_run = QPushButton("Run")
        self.btn_run.setMinimumWidth(90)
        self.btn_run.clicked.connect(self._on_run)
        self.btn_stop = QPushButton("Stop")
        self.btn_stop.setEnabled(False)
        self.btn_stop.clicked.connect(self._on_stop)
        btn_load_cfg = QPushButton("Load config…")
        btn_load_cfg.clicked.connect(self._on_load_config)
        btn_save_cfg = QPushButton("Save config…")
        btn_save_cfg.clicked.connect(self._on_save_config)
        btn_load_run = QPushButton("Load run…")
        btn_load_run.clicked.connect(self._on_load_run)
        for w in (self.btn_run, self.btn_stop, btn_load_cfg, btn_save_cfg, btn_load_run):
            tb.addWidget(w)

        self.status = self.statusBar()
        self.status.showMessage("Ready." if BINARY.exists()
                                else f"Binary not built yet: {BINARY}")

        self._runner = None
        self._xsec_mode = False

        f = QFont()
        f.setPointSize(max(11, f.pointSize()))
        self.setFont(f)

    # ── running ─────────────────────────────────────────────────────────

    def _start(self, cfg, run_name, extra_args, message):
        out_dir = self.config_panel.out_dir.text().strip() or str(PROJECT_DIR / "results")
        Path(out_dir).mkdir(parents=True, exist_ok=True)
        self.results.clear_log()
        self.results.setCurrentIndex(0)
        self.btn_run.setEnabled(False)
        self.btn_stop.setEnabled(True)
        self.status.showMessage(message)
        self._runner = SimRunner(cfg, out_dir, run_name, extra_args)
        self._runner.log_line.connect(self.results.append_log)
        self._runner.finished.connect(self._on_run_finished)
        self._runner.failed.connect(self._on_run_failed)
        self._runner.stopped.connect(self._on_run_stopped)
        self._runner.start()

    def _on_run(self):
        try:
            cfg = self.config_panel.to_config_dict()
        except ValueError as exc:
            QMessageBox.warning(self, "Invalid configuration", str(exc))
            return
        n_points = (len(cfg["source"]["initial_energies_eV"]) *
                    len(cfg["scan"]["field_kv_per_cm"]))
        self._xsec_mode = False
        self._start(cfg, self.config_panel.run_name.text().strip(), None,
                    f"Running {n_points} scan point(s)…")

    def _on_cross_sections(self):
        try:
            cfg = self.config_panel.to_config_dict()
        except ValueError as exc:
            QMessageBox.warning(self, "Invalid configuration", str(exc))
            return
        self._xsec_mode = True
        self._start(cfg, "cross_sections", ["--dump-cross-sections"],
                    "Computing cross sections…")

    def _on_stop(self):
        if self._runner:
            self._runner.stop()
            self.status.showMessage("Stopping…")

    def _on_run_finished(self, run_dir: str):
        self.btn_run.setEnabled(True)
        self.btn_stop.setEnabled(False)
        warned = (self._runner is not None and
                  self._runner.exit_code == SimRunner.EXIT_WARNINGS)
        if self._xsec_mode:
            self.results.load_cross_sections(run_dir)
            self.results.setCurrentIndex(self.results.count() - 1)
            self.status.showMessage("Cross sections ready.")
            return
        self.results.load_run(run_dir)
        self.results.setCurrentIndex(3)   # Scan summary
        self.status.showMessage(
            ("Finished with warnings — see the log. " if warned else "Finished. ")
            + f"Output: {run_dir}")

    def _on_run_failed(self, msg: str):
        self.btn_run.setEnabled(True)
        self.btn_stop.setEnabled(False)
        self.status.showMessage("Failed.")
        self.results.append_log(f"\n[GUI] {msg}")
        QMessageBox.critical(self, "Simulation failed", msg)

    def _on_run_stopped(self):
        self.btn_run.setEnabled(True)
        self.btn_stop.setEnabled(False)
        self.status.showMessage("Stopped by the user.")

    # ── config / run I/O ────────────────────────────────────────────────

    def _on_load_config(self):
        path, _ = QFileDialog.getOpenFileName(
            self, "Load configuration", str(PROJECT_DIR / "config"), "JSON files (*.json)")
        if not path:
            return
        try:
            self.config_panel.load_from_dict(json.loads(Path(path).read_text()))
            self.status.showMessage(f"Loaded {path}")
        except (OSError, ValueError) as exc:
            QMessageBox.critical(self, "Load failed", str(exc))

    def _on_save_config(self):
        path, _ = QFileDialog.getSaveFileName(
            self, "Save configuration", str(PROJECT_DIR / "config" / "my_gas_study.json"),
            "JSON files (*.json)")
        if not path:
            return
        try:
            cfg = self.config_panel.to_config_dict()
            Path(path).write_text(json.dumps(cfg, indent=2) + "\n")
            self.status.showMessage(f"Saved {path}")
        except (OSError, ValueError) as exc:
            QMessageBox.critical(self, "Save failed", str(exc))

    def _on_load_run(self):
        d = QFileDialog.getExistingDirectory(
            self, "Open a run directory", self.config_panel.out_dir.text())
        if not d:
            return
        self.results.load_run(d)
        cfg_path = Path(d) / "run_config.json"
        if cfg_path.exists():
            try:
                self.config_panel.load_from_dict(json.loads(cfg_path.read_text()))
            except (OSError, ValueError):
                pass
        self.results.setCurrentIndex(3)
        self.status.showMessage(f"Loaded run {d}")

    def closeEvent(self, event):
        if self._runner and self._runner.isRunning():
            self._runner.stop()
            self._runner.wait(3000)
        self.results.shutdown()
        super().closeEvent(event)


# ---------------------------------------------------------------------------
# Entry point
# ---------------------------------------------------------------------------

def main():
    app = QApplication(sys.argv)
    app.setApplicationName("Gas Study")
    win = MainWindow()
    # Start from the committed default so the GUI opens on the documented study.
    default_cfg = PROJECT_DIR / "config" / "default_gas_study.json"
    if default_cfg.exists():
        try:
            win.config_panel.load_from_dict(json.loads(default_cfg.read_text()))
        except (OSError, ValueError):
            pass
    win.show()
    sys.exit(app.exec_())


if __name__ == "__main__":
    main()
