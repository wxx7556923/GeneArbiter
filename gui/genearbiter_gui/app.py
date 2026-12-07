"""Compact single-page Windows interface for GeneArbiter.

The interface only collects inputs and calls the bundled public CLI. Annotation
scoring, evidence interpretation, ID reconciliation and GFF release stay in the
GeneArbiter core.
"""

from __future__ import annotations

import argparse
import os
import re
import sys
from datetime import datetime
from pathlib import Path

from PySide6.QtCore import Qt, QTimer, QUrl
from PySide6.QtGui import QColor, QCloseEvent, QDesktopServices, QPainter, QPolygon
from PySide6.QtWidgets import (
    QAbstractButton,
    QAbstractItemView,
    QApplication,
    QCheckBox,
    QComboBox,
    QDialog,
    QFileDialog,
    QFrame,
    QGridLayout,
    QHBoxLayout,
    QHeaderView,
    QLabel,
    QLineEdit,
    QMainWindow,
    QMessageBox,
    QPlainTextEdit,
    QProgressBar,
    QPushButton,
    QScrollArea,
    QSpinBox,
    QTableWidget,
    QTableWidgetItem,
    QTextBrowser,
    QVBoxLayout,
    QWidget,
)

from . import __version__
from .model import (
    PROFILE_CHOICES,
    CandidateInput,
    RunRequest,
    build_worker_arguments,
    source_name_from_path,
    validate_request,
)
from .runner import WorkflowRunner


GFF_FILTER = "GFF3 annotation (*.gff3 *.gff *.gff3.gz *.gff.gz);;All files (*)"
FASTA_FILTER = "Genome FASTA (*.fa *.fasta *.fna);;All files (*)"
TSV_FILTER = "Tab-separated evidence (*.tsv *.txt);;All files (*)"
PROTEIN_FILTER = "Protein alignment GFF (*.gff3 *.gff *.gtf);;All files (*)"

STYLE = """
QMainWindow {
  background: #dde4de;
}
QWidget {
  color: #21302a;
  font-family: "Segoe UI", "Helvetica Neue", Arial, sans-serif;
  font-size: 11pt;
}
QFrame#page {
  background: #fbfaf5;
  border: 1px solid #c5cdc6;
  border-radius: 10px;
}
QFrame#hero {
  background: qlineargradient(x1:0, y1:0, x2:1, y2:1, stop:0 #153c33, stop:1 #1e5245);
  border: none;
  border-radius: 8px;
}
QLabel#title {
  color: #fffdf6;
  font-size: 27pt;
  font-weight: 700;
  letter-spacing: 0.4px;
}
QLabel#subtitle {
  color: #dfece5;
  font-size: 11pt;
}
QLabel#version {
  color: #b7cec2;
  font-size: 9.5pt;
}
QFrame#section {
  background: #ffffff;
  border: 1px solid #d5dcd6;
  border-radius: 8px;
}
QLabel#sectionTitle {
  color: #164036;
  font-size: 12.5pt;
  font-weight: 700;
  padding-bottom: 2px;
}
QLabel#fieldLabel {
  color: #2b3c35;
  font-weight: 600;
}
QLabel#hint {
  color: #5d6c65;
  font-size: 10pt;
}
QLabel#warning {
  color: #6b4715;
  background: #fff8e6;
  border: 1px solid #e7d2a1;
  border-left: 4px solid #c99736;
  border-radius: 6px;
  padding: 10px 14px;
  font-size: 10.5pt;
}
QLineEdit, QComboBox, QSpinBox, QTableWidget, QPlainTextEdit {
  background: #ffffff;
  border: 1px solid #b9c5be;
  border-radius: 5px;
  padding: 6px 9px;
  selection-background-color: #246855;
  selection-color: #ffffff;
}
QLineEdit:focus, QComboBox:focus, QSpinBox:focus, QTableWidget:focus, QPlainTextEdit:focus {
  border: 1.5px solid #246855;
}
QLineEdit:disabled, QComboBox:disabled, QSpinBox:disabled, QTableWidget:disabled {
  background: #f3f6f4;
  color: #7c8982;
}
QPlainTextEdit#logBox {
  font-family: "Cascadia Mono", "Consolas", "Courier New", monospace;
  font-size: 10pt;
  background: #f7f9f8;
}
QPushButton {
  background: #eef3ef;
  color: #21302a;
  border: 1px solid #b7c4bc;
  border-radius: 6px;
  padding: 7px 14px;
  font-weight: 500;
}
QPushButton:hover {
  background: #e1ebe4;
  border-color: #9cb0a4;
}
QPushButton:pressed {
  background: #d5e2d9;
}
QPushButton:disabled {
  color: #97a39d;
  background: #f1f4f2;
  border-color: #d6ddd8;
}
QPushButton#primary {
  color: #ffffff;
  background: #1f604e;
  border: 1px solid #174c3d;
  font-size: 11.5pt;
  font-weight: 700;
  padding: 10px 26px;
}
QPushButton#primary:hover {
  background: #27735e;
}
QPushButton#primary:pressed {
  background: #194f40;
}
QPushButton#primary:disabled {
  color: #d4e2dc;
  background: #7ba396;
  border-color: #7ba396;
}
QPushButton#danger {
  color: #932e26;
  background: #fdf2f1;
  border: 1px solid #dfb6b2;
  font-weight: 600;
  padding: 9px 18px;
}
QPushButton#danger:hover {
  background: #f9e3e1;
}
QCheckBox {
  spacing: 6px;
  font-size: 10.5pt;
}
QHeaderView::section {
  background: #edf2ee;
  color: #364740;
  font-weight: 600;
  border: none;
  border-bottom: 1px solid #cfd8d2;
  padding: 7px 8px;
}
QProgressBar {
  border: 1px solid #b9c5be;
  border-radius: 5px;
  text-align: center;
  background: #f5f7f6;
  min-height: 22px;
  font-size: 10pt;
  font-weight: 600;
}
QProgressBar::chunk {
  background: #2f7a65;
  border-radius: 4px;
}
QScrollArea {
  border: none;
  background: transparent;
}
"""


class FoldButton(QAbstractButton):
    """Dog-ear help affordance in the page header."""

    def __init__(self, parent: QWidget | None = None) -> None:
        super().__init__(parent)
        self.setFixedSize(60, 60)
        self.setToolTip("View input format guide and usage notes")
        self.setCursor(Qt.CursorShape.PointingHandCursor)

    def paintEvent(self, _event) -> None:  # noqa: N802
        painter = QPainter(self)
        painter.setRenderHint(QPainter.RenderHint.Antialiasing)
        painter.setPen(Qt.PenStyle.NoPen)
        painter.setBrush(QColor("#eef5f0" if self.underMouse() else "#d8e5dd"))
        painter.drawPolygon(QPolygon([self.rect().topRight(), self.rect().bottomRight(), self.rect().topLeft()]))
        painter.setPen(QColor("#245244"))
        font = painter.font()
        font.setBold(True)
        font.setPointSize(13)
        painter.setFont(font)
        painter.drawText(self.rect().adjusted(22, 0, 0, -22), Qt.AlignmentFlag.AlignCenter, "?")
        painter.end()


class PathPicker(QWidget):
    def __init__(
        self,
        *,
        file_filter: str = "All files (*)",
        directory: bool = False,
        output_target: bool = False,
        placeholder: str = "",
    ) -> None:
        super().__init__()
        self.file_filter = file_filter
        self.directory = directory
        self.output_target = output_target
        self.edit = QLineEdit()
        self.edit.setPlaceholderText(placeholder)
        button = QPushButton("Browse...")
        button.setMinimumWidth(96)
        button.clicked.connect(self.browse)
        layout = QHBoxLayout(self)
        layout.setContentsMargins(0, 0, 0, 0)
        layout.setSpacing(8)
        layout.addWidget(self.edit, 1)
        layout.addWidget(button)

    def text(self) -> str:
        return self.edit.text().strip()

    def browse(self) -> None:
        start = self.text() or str(Path.home())
        if self.directory or self.output_target:
            chosen = QFileDialog.getExistingDirectory(self, "Select Directory", start)
            if chosen and self.output_target:
                stamp = datetime.now().strftime("%Y%m%d_%H%M%S")
                chosen = str(Path(chosen) / f"GeneArbiter_run_{stamp}")
        else:
            chosen, _ = QFileDialog.getOpenFileName(self, "Select File", start, self.file_filter)
        if chosen:
            self.edit.setText(chosen)


class Section(QFrame):
    def __init__(self, title: str) -> None:
        super().__init__()
        self.setObjectName("section")
        self.content = QVBoxLayout(self)
        self.content.setContentsMargins(18, 14, 18, 15)
        self.content.setSpacing(10)
        heading = QLabel(title)
        heading.setObjectName("sectionTitle")
        self.content.addWidget(heading)


class HelpDialog(QDialog):
    def __init__(self, parent: QWidget | None = None) -> None:
        super().__init__(parent)
        self.setWindowTitle("GeneArbiter Input Guide")
        self.resize(740, 640)
        layout = QVBoxLayout(self)
        layout.setContentsMargins(16, 16, 16, 16)
        layout.setSpacing(12)
        browser = QTextBrowser()
        browser.setHtml(
            """
            <style>
              body { font-family: "Segoe UI", Arial, sans-serif; font-size: 11pt; color: #21302a; line-height: 1.55; }
              h2 { color: #164036; margin-top: 0; font-size: 16pt; }
              h3 { color: #1f5748; margin-top: 16px; margin-bottom: 6px; font-size: 12.5pt; }
              p { margin: 6px 0; }
              code { background: #eef3ef; padding: 1px 5px; border-radius: 3px; font-family: Consolas, monospace; font-size: 10pt; }
              pre { background: #f4f7f5; border: 1px solid #d5dcd6; border-radius: 5px; padding: 10px; font-family: Consolas, monospace; font-size: 9.8pt; white-space: pre-wrap; }
            </style>
            <h2>GeneArbiter Input Guide</h2>
            <h3>GFF3 Annotations &amp; Priority</h3>
            <p><b>Current Annotation GFF3</b> is the genome-wide annotation backbone to be revised.
            You may provide <b>1–3 candidate GFF3</b> files. Candidate order is only used as a
            tie-breaking source priority when evidence is close and never overrides clear biological evidence.</p>
            <h3>RNA Splice Junction Evidence</h3>
            <p>Provide <code>merged_splice_junctions.tsv</code> containing at least these columns:</p>
            <pre>chrom\tintron_start_1based\tintron_end_1based\tstrand\tjunction_read_count\tsample_support_count\tsupporting_samples</pre>
            <p>Coordinates are 1-based closed intervals; <code>chrom</code> names must match the GFF3 files.</p>
            <h3>Homologous Protein Evidence</h3>
            <p>Provide a miniprot/Spaln-style GFF3 or GTF file. Primary alignment features should be
            <code>mRNA</code>, <code>match</code>, <code>protein_match</code>, or
            <code>cDNA_match</code>; including <code>Target</code> and <code>Identity</code> attributes is recommended.</p>
            <h3>Long-Read Evidence Directory</h3>
            <p>Select the GeneArbiter long-read summary directory. Each source subdirectory is expected to contain
            <code>long_read_model_support_by_model.tsv</code> and
            <code>long_read_set_support_by_locus.tsv</code>.</p>
            <h3>Reference Genome FASTA</h3>
            <p>Optional but recommended for coordinate, CDS, internal stop codon, and splice-site checks.
            Must match the exact genome assembly used by all GFF3 and evidence files.</p>
            <h3>Outputs &amp; API Key Handling</h3>
            <p>The output directory contains the clean GFF3, trace GFF3, compact ID mapping, and run summary.
            Your API key is passed only to the current worker process and is never written to configuration files,
            logs, or results.</p>
            """
        )
        layout.addWidget(browser)
        close = QPushButton("Close")
        close.setMinimumWidth(96)
        close.clicked.connect(self.accept)
        layout.addWidget(close, alignment=Qt.AlignmentFlag.AlignRight)


class MainWindow(QMainWindow):
    def __init__(self) -> None:
        super().__init__()
        self.setWindowTitle(f"GeneArbiter {__version__}")
        self.resize(940, 860)
        self.setMinimumSize(820, 700)
        self.runner = WorkflowRunner(self)
        self.runner.output.connect(self.append_output)
        self.runner.started.connect(self.run_started)
        self.runner.finished.connect(self.run_finished)
        self.runner.failed_to_start.connect(self.run_failed_to_start)
        self.last_output_dir = ""
        self._candidate_buttons: list[QPushButton] = []
        self._build_ui()

    @staticmethod
    def _field_label(text: str) -> QLabel:
        label = QLabel(text)
        label.setObjectName("fieldLabel")
        return label

    def _build_ui(self) -> None:
        scroll = QScrollArea()
        scroll.setWidgetResizable(True)
        host = QWidget()
        outer = QVBoxLayout(host)
        outer.setContentsMargins(24, 20, 24, 24)
        page = QFrame()
        page.setObjectName("page")
        self.page_layout = QVBoxLayout(page)
        self.page_layout.setContentsMargins(20, 18, 20, 20)
        self.page_layout.setSpacing(13)
        outer.addWidget(page)
        outer.addStretch(1)
        scroll.setWidget(host)
        self.setCentralWidget(scroll)
        self._add_header()
        self._add_annotations()
        self._add_evidence()
        self._add_service()
        self._add_output()
        self._add_actions()

    def _add_header(self) -> None:
        hero = QFrame()
        hero.setObjectName("hero")
        layout = QHBoxLayout(hero)
        layout.setContentsMargins(22, 14, 0, 14)
        text = QVBoxLayout()
        text.setSpacing(3)
        title = QLabel("GeneArbiter")
        title.setObjectName("title")
        subtitle = QLabel("Evidence-guided gene annotation arbitration")
        subtitle.setObjectName("subtitle")
        version = QLabel(f"Windows Desktop · Core {__version__}")
        version.setObjectName("version")
        text.addWidget(title)
        text.addWidget(subtitle)
        text.addWidget(version)
        layout.addLayout(text, 1)
        fold = FoldButton()
        fold.clicked.connect(self.show_help)
        layout.addWidget(fold, alignment=Qt.AlignmentFlag.AlignTop | Qt.AlignmentFlag.AlignRight)
        self.page_layout.addWidget(hero)

    def _add_annotations(self) -> None:
        section = Section("01  Annotation Files")
        grid = QGridLayout()
        grid.setHorizontalSpacing(12)
        grid.setVerticalSpacing(9)
        self.current = PathPicker(
            file_filter=GFF_FILTER,
            placeholder="Required · Current genome-wide annotation GFF3 to revise",
        )
        self.fasta = PathPicker(
            file_filter=FASTA_FILTER,
            placeholder="Optional · Recommended for CDS and coding quality checks",
        )
        grid.addWidget(self._field_label("Current Annotation GFF3 *"), 0, 0)
        grid.addWidget(self.current, 0, 1)
        grid.addWidget(self._field_label("Reference Genome FASTA"), 1, 0)
        grid.addWidget(self.fasta, 1, 1)
        grid.setColumnStretch(1, 1)
        section.content.addLayout(grid)

        cand_label = self._field_label("Candidate GFF3 Files * (1–3 files; top-to-bottom priority when evidence is close)")
        section.content.addWidget(cand_label)

        self.candidates = QTableWidget(0, 2)
        self.candidates.setHorizontalHeaderLabels(["Source Name", "GFF3 Path"])
        self.candidates.horizontalHeader().setSectionResizeMode(0, QHeaderView.ResizeMode.ResizeToContents)
        self.candidates.horizontalHeader().setSectionResizeMode(1, QHeaderView.ResizeMode.Stretch)
        self.candidates.verticalHeader().setVisible(False)
        self.candidates.verticalHeader().setDefaultSectionSize(34)
        self.candidates.setSelectionBehavior(QAbstractItemView.SelectionBehavior.SelectRows)
        self.candidates.setSelectionMode(QAbstractItemView.SelectionMode.SingleSelection)
        self.candidates.setMinimumHeight(132)
        self.candidates.setMaximumHeight(168)
        section.content.addWidget(self.candidates)

        buttons = QHBoxLayout()
        buttons.setSpacing(8)
        for label, callback in (
            ("+ Add Candidate", self.choose_candidates),
            ("↑ Move Up", lambda: self.move_candidate(-1)),
            ("↓ Move Down", lambda: self.move_candidate(1)),
            ("Remove", self.remove_candidate),
        ):
            button = QPushButton(label)
            button.clicked.connect(callback)
            self._candidate_buttons.append(button)
            buttons.addWidget(button)
        buttons.addStretch(1)
        section.content.addLayout(buttons)
        self.page_layout.addWidget(section)

    def _add_evidence(self) -> None:
        section = Section("02  Supporting Evidence (Optional)")
        grid = QGridLayout()
        grid.setHorizontalSpacing(12)
        grid.setVerticalSpacing(9)
        self.rna = PathPicker(file_filter=TSV_FILTER, placeholder="merged_splice_junctions.tsv")
        self.protein = PathPicker(file_filter=PROTEIN_FILTER, placeholder="miniprot / Spaln alignment GFF3 or GTF")
        self.long_read = PathPicker(directory=True, placeholder="GeneArbiter long-read summary directory")
        for row, (label, picker) in enumerate(
            (
                ("RNA Splice Junctions", self.rna),
                ("Homologous Protein", self.protein),
                ("Long-Read Directory", self.long_read),
            )
        ):
            grid.addWidget(self._field_label(label), row, 0)
            grid.addWidget(picker, row, 1)
        grid.setColumnStretch(1, 1)
        section.content.addLayout(grid)
        hint = QLabel("All evidence coordinates and chromosome names must match the GFF3 files. Click '?' in the top-right corner for format details.")
        hint.setObjectName("hint")
        hint.setWordWrap(True)
        section.content.addWidget(hint)
        self.page_layout.addWidget(section)

    def _add_service(self) -> None:
        section = Section("03  Model Service")
        grid = QGridLayout()
        grid.setHorizontalSpacing(12)
        grid.setVerticalSpacing(9)
        self.service = QComboBox()
        self.service.addItem("DeepSeek API")
        self.model = QComboBox()
        for choice in PROFILE_CHOICES:
            self.model.addItem(choice.label, choice.profile)
        self.api_key = QLineEdit()
        self.api_key.setEchoMode(QLineEdit.EchoMode.Password)
        self.api_key.setPlaceholderText("Passed only to this run; never saved to disk")
        show_key = QCheckBox("Show")
        show_key.toggled.connect(
            lambda checked: self.api_key.setEchoMode(
                QLineEdit.EchoMode.Normal if checked else QLineEdit.EchoMode.Password
            )
        )
        key_row = QHBoxLayout()
        key_row.setSpacing(10)
        key_row.addWidget(self.api_key, 1)
        key_row.addWidget(show_key)
        self.workers = QSpinBox()
        self.workers.setRange(1, 64)
        self.workers.setValue(4)
        self.workers.setToolTip("Number of concurrent API requests (not CPU threads).")
        grid.addWidget(self._field_label("API Provider"), 0, 0)
        grid.addWidget(self.service, 0, 1)
        grid.addWidget(self._field_label("Model"), 0, 2)
        grid.addWidget(self.model, 0, 3)
        grid.addWidget(self._field_label("API Key *"), 1, 0)
        grid.addLayout(key_row, 1, 1, 1, 3)
        grid.addWidget(self._field_label("Concurrent Requests"), 2, 0)
        grid.addWidget(self.workers, 2, 1)
        fixed = QLabel("Temperature is fixed at 0; arbitration rules are enforced by GeneArbiter.")
        fixed.setObjectName("hint")
        fixed.setWordWrap(True)
        grid.addWidget(fixed, 2, 2, 1, 2)
        grid.setColumnStretch(1, 1)
        grid.setColumnStretch(3, 2)
        section.content.addLayout(grid)
        self.page_layout.addWidget(section)

    def _add_output(self) -> None:
        section = Section("04  Output")
        grid = QGridLayout()
        grid.setHorizontalSpacing(12)
        self.output_dir = PathPicker(
            output_target=True,
            placeholder="Select a parent folder to create a new timestamped run directory",
        )
        grid.addWidget(self._field_label("New Output Directory *"), 0, 0)
        grid.addWidget(self.output_dir, 0, 1)
        grid.setColumnStretch(1, 1)
        section.content.addLayout(grid)
        self.page_layout.addWidget(section)

        tips = QLabel(
            "1. Current GFF3 is the full annotation backbone.   "
            "2. Candidate order acts as a tie-breaker only when evidence is close.   "
            "3. All inputs must match the same genome assembly."
        )
        tips.setWordWrap(True)
        tips.setObjectName("warning")
        self.page_layout.addWidget(tips)

    def _add_actions(self) -> None:
        row = QHBoxLayout()
        row.setSpacing(10)
        self.status = QLabel("Ready")
        self.status.setObjectName("hint")
        row.addWidget(self.status, 1)
        self.run_button = QPushButton("Run GeneArbiter")
        self.run_button.setObjectName("primary")
        self.run_button.clicked.connect(self.start_run)
        self.stop_button = QPushButton("Stop")
        self.stop_button.setObjectName("danger")
        self.stop_button.clicked.connect(self.runner.stop)
        self.stop_button.hide()
        row.addWidget(self.stop_button)
        row.addWidget(self.run_button)
        self.page_layout.addLayout(row)

        self.runtime = QFrame()
        self.runtime.setObjectName("section")
        layout = QVBoxLayout(self.runtime)
        layout.setContentsMargins(16, 14, 16, 14)
        layout.setSpacing(10)
        self.progress = QProgressBar()
        self.progress.setRange(0, 0)
        layout.addWidget(self.progress)
        controls = QHBoxLayout()
        self.toggle_log = QPushButton("Show Run Log")
        self.toggle_log.setCheckable(True)
        self.toggle_log.toggled.connect(self.toggle_runtime_log)
        self.open_results = QPushButton("Open Results Folder")
        self.open_results.clicked.connect(self.open_result_directory)
        self.open_results.hide()
        controls.addWidget(self.toggle_log)
        controls.addStretch(1)
        controls.addWidget(self.open_results)
        layout.addLayout(controls)
        self.log = QPlainTextEdit()
        self.log.setObjectName("logBox")
        self.log.setReadOnly(True)
        self.log.setMaximumBlockCount(5000)
        self.log.setMinimumHeight(170)
        self.log.hide()
        layout.addWidget(self.log)
        self.runtime.hide()
        self.page_layout.addWidget(self.runtime)

    def choose_candidates(self) -> None:
        remaining = 3 - self.candidates.rowCount()
        if remaining <= 0:
            QMessageBox.information(self, "Candidate Limit", "A maximum of 3 candidate GFF3 files is allowed.")
            return
        paths, _ = QFileDialog.getOpenFileNames(self, "Select Candidate GFF3 Files", str(Path.home()), GFF_FILTER)
        for path in paths[:remaining]:
            row = self.candidates.rowCount()
            self.candidates.insertRow(row)
            self.candidates.setItem(row, 0, QTableWidgetItem(source_name_from_path(path, row + 1)))
            self.candidates.setItem(row, 1, QTableWidgetItem(path))

    def move_candidate(self, offset: int) -> None:
        row = self.candidates.currentRow()
        target = row + offset
        if row < 0 or target < 0 or target >= self.candidates.rowCount():
            return
        values = [[self.candidates.item(r, c).text() if self.candidates.item(r, c) else "" for c in range(2)] for r in (row, target)]
        for column in range(2):
            self.candidates.setItem(row, column, QTableWidgetItem(values[1][column]))
            self.candidates.setItem(target, column, QTableWidgetItem(values[0][column]))
        self.candidates.selectRow(target)

    def remove_candidate(self) -> None:
        row = self.candidates.currentRow()
        if row >= 0:
            self.candidates.removeRow(row)

    def request_from_ui(self) -> RunRequest:
        candidates = []
        for row in range(self.candidates.rowCount()):
            name = self.candidates.item(row, 0).text().strip() if self.candidates.item(row, 0) else ""
            path = self.candidates.item(row, 1).text().strip() if self.candidates.item(row, 1) else ""
            candidates.append(CandidateInput(name=name, path=path))
        return RunRequest(
            current_gff=self.current.text(),
            candidates=candidates,
            genome_fasta=self.fasta.text(),
            splice_junctions=self.rna.text(),
            protein_gff=self.protein.text(),
            long_read_support_dir=self.long_read.text(),
            output_dir=self.output_dir.text(),
            api_key=self.api_key.text().strip(),
            profile=str(self.model.currentData()),
            workers=self.workers.value(),
        )

    def start_run(self) -> None:
        request = self.request_from_ui()
        validation = validate_request(request)
        if validation.errors:
            QMessageBox.critical(self, "Input Validation Failed", "\n".join(f"• {item}" for item in validation.errors))
            return
        if validation.warnings:
            answer = QMessageBox.warning(
                self,
                "Pre-Run Warning",
                "\n".join(f"• {item}" for item in validation.warnings) + "\n\nContinue anyway?",
                QMessageBox.StandardButton.Yes | QMessageBox.StandardButton.Cancel,
                QMessageBox.StandardButton.Cancel,
            )
            if answer != QMessageBox.StandardButton.Yes:
                return
        self.last_output_dir = str(Path(request.output_dir).expanduser().resolve())
        self.log.clear()
        self.runtime.show()
        self.open_results.hide()
        self.progress.setRange(0, 0)
        self.status.setText("Starting...")
        self.set_inputs_enabled(False)
        self.runner.start(
            build_worker_arguments(request),
            request.api_key,
            str(Path.home()),
        )
        self.api_key.clear()

    def set_inputs_enabled(self, enabled: bool) -> None:
        for widget in (
            self.current, self.fasta, self.candidates, self.rna, self.protein, self.long_read,
            self.service, self.model, self.api_key, self.workers, self.output_dir,
            *self._candidate_buttons,
        ):
            widget.setEnabled(enabled)
        self.run_button.setEnabled(enabled)
        self.stop_button.setVisible(not enabled)

    def run_started(self) -> None:
        self.status.setText("Running GeneArbiter...")

    def append_output(self, text: str) -> None:
        self.log.appendPlainText(text.rstrip("\n"))
        match = re.search(r"\] run ([a-z_]+)", text)
        if match:
            labels = {
                "normalize_gffs": "Normalizing GFF3 files",
                "validate_candidates": "Validating candidate models",
                "audit_eligibility": "Auditing candidate eligibility",
                "cards": "Building arbitration cards",
                "ai_cards": "Preparing model inputs",
                "api": "Querying model service",
                "final_calls": "Compiling final calls",
                "export_gff": "Exporting candidate GFF3",
                "reconcile_ids": "Reconciling annotation IDs",
                "release_gff_qc": "Running QC and releasing GFF3",
            }
            self.status.setText(labels.get(match.group(1), match.group(1)))
        match = re.search(r"\]\s+(\d+)/(\d+)\s+\(", text)
        if match:
            done, total = int(match.group(1)), int(match.group(2))
            self.progress.setRange(0, max(total, 1))
            self.progress.setValue(done)
            self.status.setText(f"Model arbitration: {done} / {total}")

    def run_finished(self, exit_code: int) -> None:
        self.set_inputs_enabled(True)
        self.progress.setRange(0, 1)
        if exit_code == 0:
            self.progress.setValue(1)
            self.status.setText("Completed")
            results = Path(self.last_output_dir) / "results"
            expected = (
                results / "annotation.clean.gff3", results / "annotation.trace.gff3",
                results / "id_mapping.tsv.gz", results / "run_summary.txt",
            )
            if all(path.is_file() for path in expected):
                self.open_results.show()
            else:
                self.status.setText("Process exited, but public result files are incomplete")
                self.toggle_runtime_log(True)
        else:
            self.progress.setValue(0)
            self.status.setText(f"Run failed (exit code {exit_code})")
            self.toggle_runtime_log(True)

    def run_failed_to_start(self, message: str) -> None:
        self.set_inputs_enabled(True)
        self.status.setText("Failed to start GeneArbiter worker")
        QMessageBox.critical(self, "Launch Failed", message)

    def toggle_runtime_log(self, visible: bool) -> None:
        if self.toggle_log.isChecked() != visible:
            self.toggle_log.blockSignals(True)
            self.toggle_log.setChecked(visible)
            self.toggle_log.blockSignals(False)
        self.log.setVisible(visible)
        self.toggle_log.setText("Hide Run Log" if visible else "Show Run Log")

    def open_result_directory(self) -> None:
        QDesktopServices.openUrl(QUrl.fromLocalFile(str(Path(self.last_output_dir) / "results")))

    def show_help(self) -> None:
        HelpDialog(self).exec()

    def closeEvent(self, event: QCloseEvent) -> None:  # noqa: N802
        if not self.runner.running:
            event.accept()
            return
        answer = QMessageBox.question(
            self,
            "Stop Running Job?",
            "Closing the window will terminate the active GeneArbiter worker.",
            QMessageBox.StandardButton.Yes | QMessageBox.StandardButton.Cancel,
            QMessageBox.StandardButton.Cancel,
        )
        if answer == QMessageBox.StandardButton.Yes:
            self.runner.stop()
            event.accept()
        else:
            event.ignore()


def parse_args(argv: list[str] | None = None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(description="GeneArbiter Windows GUI")
    parser.add_argument("--smoke-test", action="store_true", help=argparse.SUPPRESS)
    return parser.parse_args(argv)


def main(argv: list[str] | None = None) -> int:
    args = parse_args(argv)
    if args.smoke_test:
        os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
    app = QApplication(sys.argv[:1])
    app.setApplicationName("GeneArbiter")
    app.setApplicationVersion(__version__)
    app.setStyleSheet(STYLE)
    window = MainWindow()
    if args.smoke_test:
        window.show()
        app.processEvents()
        QTimer.singleShot(0, app.quit)
        return app.exec()
    window.show()
    return app.exec()


if __name__ == "__main__":
    raise SystemExit(main())
