import sys
from dataclasses import dataclass
from pathlib import Path
from typing import Dict, List, Tuple

import numpy as np
import pandas as pd
import seaborn as sns
from PyQt5.QtCore import Qt
from PyQt5.QtWidgets import (
    QApplication,
    QComboBox,
    QDialog,
    QFileDialog,
    QHBoxLayout,
    QLabel,
    QListWidget,
    QMainWindow,
    QMessageBox,
    QPushButton,
    QVBoxLayout,
    QWidget,
)
from matplotlib.backend_bases import MouseButton, MouseEvent
from matplotlib.backends.backend_qt5agg import FigureCanvasQTAgg, NavigationToolbar2QT
from matplotlib.collections import PathCollection
from matplotlib.figure import Figure

from sigmt.utils.edi import edi_ops

if __package__:
    from .calculations import get_res_phase
else:
    from calculations import get_res_phase


@dataclass
class EDISource:
    """
    Source file information kept separately from the frequency rows.
    """

    path: Path
    header_lines: List[str]
    hmeas_count: int


def load_edi_files(file_paths: List[str]) -> Tuple[pd.DataFrame, Dict[str, EDISource]]:
    """
    Load EDI responses and retain the metadata for each source file.

    :param file_paths: Paths selected in the EDI file dialog.
    :type file_paths: List[str]
    :return: Response table indexed by row ID and source metadata keyed by unique source ID.
    :rtype: Tuple[pd.DataFrame, Dict[str, EDISource]]

    """
    frames = []
    sources: Dict[str, EDISource] = {}
    paths = [Path(file_path) for file_path in file_paths]
    original_names = {path.name.casefold() for path in paths}
    used_names = set()
    for path in paths:
        source_id = path.name
        if source_id.casefold() in used_names:
            # Keep generated IDs from taking the real filename of another selected EDI.
            suffix_number = 2
            source_id = f"{path.stem}_{suffix_number}{path.suffix}"
            while source_id.casefold() in original_names or source_id.casefold() in used_names:
                suffix_number += 1
                source_id = f"{path.stem}_{suffix_number}{path.suffix}"
        used_names.add(source_id.casefold())

        try:
            lines, components, hmeas_count = edi_ops.read_edi(file_path=str(path))
            if not components["freqs"]:
                raise ValueError("No frequency values found.")

            frame = pd.DataFrame(data=components).rename(columns={"freqs": "frequency_hz"})
            header_lines = []
            for line in lines:
                # Keep the header for export. The >FREQ block starts the response data.
                if line.lstrip().startswith(">FREQ"):
                    break
                header_lines.append(line)
                key, separator, value = line.partition("=")
                if separator and key.strip().upper() == "EMPTY":
                    # Convert the declared missing-value marker to NaN in response columns.
                    # Keep the frequency column unchanged.
                    empty_value = float(value.strip().strip('"'))
                    response_columns = frame.columns.drop("frequency_hz")
                    frame[response_columns] = frame[response_columns].replace(
                        to_replace=empty_value, value=float("nan")
                    )
        except (OSError, ValueError, UnboundLocalError) as error:
            # The EDI reader can leave its line index unset for a completely empty file.
            # Add the filename for the GUI and preserve the original error as the cause.
            raise ValueError(f"Could not load {path.name}.\n{error}") from error

        frame.insert(loc=0, column="source_id", value=source_id)
        frames.append(frame)
        sources[source_id] = EDISource(
            path=path.resolve(), header_lines=header_lines, hmeas_count=hmeas_count
        )

    data = pd.concat(objs=frames, ignore_index=True) if frames else pd.DataFrame()
    data.index.name = "row_id"
    return data, sources


def plot_sounding_curves(
    frequency_data: pd.DataFrame, figure: Figure, components: Tuple[str, str],
) -> Dict[PathCollection, Tuple[np.ndarray, np.ndarray]]:
    """
    Plot the selected impedance or tipper pair for the loaded EDI sources.

    :param frequency_data: Response table from the EDI loader.
    :type frequency_data: pd.DataFrame
    :param figure: Matplotlib figure embedded in the sounding curves window.
    :type figure: Figure
    :param components: Pair of response column prefixes to display.
    :type components: Tuple[str, str]
    :return: Original row IDs and offsets for each scatter collection.
    :rtype: Dict[PathCollection, Tuple[np.ndarray, np.ndarray]]

    """
    top_axis, bottom_axis = figure.subplots(nrows=2, sharex=True)
    is_tipper = components == ("tzx", "tzy")
    groups = frequency_data.groupby(by="source_id", sort=False)
    colors = sns.color_palette(palette="husl", n_colors=groups.ngroups)
    scatter_rows = {}
    for (_, rows), color in zip(groups, colors):
        row_ids = rows.index.to_numpy()
        frequency = rows["frequency_hz"].to_numpy()
        valid_frequency = np.isfinite(frequency) & (frequency > 0)
        for component, marker in zip(components, ("s", "o")):
            real = rows[f"{component}_r"].to_numpy()
            imag = rows[f"{component}_i"].to_numpy()
            if is_tipper:
                for axis, values in ((top_axis, real), (bottom_axis, imag)):
                    valid = valid_frequency & np.isfinite(values)
                    if valid.any():
                        scatter = axis.scatter(
                            x=frequency[valid], y=values[valid], color=color, marker=marker
                        )
                        scatter_rows[scatter] = row_ids[valid]
                continue

            complete = valid_frequency & np.isfinite(real) & np.isfinite(imag)
            complete &= (real != 0) | (imag != 0)
            if not complete.any():
                continue

            x = frequency[complete]
            real, imag = real[complete], imag[complete]
            if component == "zyx":
                # Reverse the YX sign to map its usual third-quadrant phase to 0–90 degrees.
                real, imag = -real, -imag
            resistivity, phase = get_res_phase(
                frequency_hz=x, real=real, imag=imag
            )
            top_scatter = top_axis.scatter(x=x, y=resistivity, color=color, marker=marker)
            bottom_scatter = bottom_axis.scatter(x=x, y=phase, color=color, marker=marker)
            scatter_rows[top_scatter] = scatter_rows[bottom_scatter] = row_ids[complete]

    bottom_axis.set_xscale("log")
    bottom_axis.invert_xaxis()
    bottom_axis.set_xlabel("Frequency (Hz)")
    if is_tipper:
        top_axis.set_ylabel("Real tipper")
        bottom_axis.set_ylabel("Imaginary tipper")
    else:
        top_axis.set_yscale("log")
        top_axis.set_ylabel("Apparent resistivity (Ω·m)")
        bottom_axis.set_ylabel("Phase (°)")
    for axis in (top_axis, bottom_axis):
        axis.grid(which="both", linewidth=0.4)

    if not scatter_rows:
        top_axis.text(
            x=0.5, y=0.5, s="No data for the selected components",
            transform=top_axis.transAxes, ha="center", va="center",
        )

    # Save the original offsets and their row IDs so undo can restore hidden points.
    return {scatter: (rows, scatter.get_offsets().copy()) for scatter, rows in scatter_rows.items()}


class EDIMergerWindow(QMainWindow):
    """
    Main window for the standalone EDI Merger.
    """

    def __init__(self) -> None:
        """
        Create the File menu, embedded plot, and file status controls.

        :return: None
        :rtype: NoneType

        """
        super().__init__()
        self.setWindowTitle("EDI Merger")
        screen = QApplication.primaryScreen()
        if screen is None:
            width, height = 900, 680
        else:
            available = screen.availableGeometry()
            width = int(available.width() * 0.7)
            height = int(available.height() * 0.8)
        self.setMinimumSize(min(500, width), min(400, height))
        self.resize(width, height)
        self.data = pd.DataFrame()
        self.sources: Dict[str, EDISource] = {}
        # Each component pair has its own ordered list of exclusions for undo.
        self.excluded_rows: Dict[Tuple[str, str], List[int]] = {}
        self.plot_points: Dict[PathCollection, Tuple[np.ndarray, np.ndarray]] = {}

        file_menu = self.menuBar().addMenu("&File")
        select_action = file_menu.addAction("Select EDI Files…")
        select_action.triggered.connect(self.select_edi_files)
        export_action = file_menu.addAction("Export EDI File…")
        export_action.setEnabled(False)
        file_menu.addSeparator()
        exit_action = file_menu.addAction("E&xit")
        exit_action.setShortcut("Ctrl+Q")
        exit_action.triggered.connect(self.close)

        plot_panel = QWidget(parent=self)
        self.setCentralWidget(plot_panel)
        layout = QVBoxLayout(plot_panel)
        self.component_selector = QComboBox(parent=plot_panel)
        self.component_selector.setAccessibleName("Sounding curve components")
        self.component_selector.addItem("Zxy–Zyx", userData=("zxy", "zyx"))
        self.component_selector.addItem("Zxx–Zyy", userData=("zxx", "zyy"))
        self.component_selector.addItem("Tzx–Tzy", userData=("tzx", "tzy"))
        self.component_selector.setEnabled(False)
        self.component_selector.currentIndexChanged.connect(self.show_sounding_curves)
        component_label = QLabel("Sounding curve components")
        component_label.setBuddy(self.component_selector)
        self.edit_button = QPushButton("Start Editing")
        self.edit_button.setCheckable(True)
        self.edit_button.setEnabled(False)
        self.undo_button = QPushButton("Undo")
        self.undo_button.setEnabled(False)
        self.undo_button.setToolTip("Restore the last exclusion in this view (or right-click).")
        self.undo_button.clicked.connect(self.undo_point_exclusion)
        self.edit_button.toggled.connect(self.update_editing_controls)
        self.reset_axis_button = QPushButton("Reset Axis")
        self.reset_axis_button.setEnabled(False)
        self.reset_axis_button.setToolTip("Fit both panels to the visible points.")
        self.reset_axis_button.clicked.connect(self.reset_axis_limits)
        component_layout = QHBoxLayout()
        component_layout.addWidget(component_label)
        component_layout.addWidget(self.component_selector)
        component_layout.addWidget(self.edit_button)
        component_layout.addWidget(self.undo_button)
        component_layout.addWidget(self.reset_axis_button)
        component_layout.addStretch()
        layout.addLayout(component_layout)
        self.figure = Figure(tight_layout=True)
        self.canvas = FigureCanvasQTAgg(figure=self.figure)
        self.canvas.mpl_connect("button_press_event", self.on_plot_click)
        self.canvas.setFocusPolicy(Qt.StrongFocus)
        self.plot_toolbar = NavigationToolbar2QT(canvas=self.canvas, parent=plot_panel)
        self.plot_prompt = QLabel("Select EDI files to view sounding curves.")
        self.plot_prompt.setAlignment(Qt.AlignCenter)
        layout.addWidget(self.plot_prompt, stretch=1)
        layout.addWidget(self.plot_toolbar)
        layout.addWidget(self.canvas, stretch=1)
        self.plot_toolbar.hide()
        self.canvas.hide()

        status_bar = self.statusBar()
        status_bar.showMessage("No EDI files loaded")
        self.show_loaded_files_button = QPushButton("Show Loaded EDI Files")
        self.show_loaded_files_button.setEnabled(False)
        self.show_loaded_files_button.clicked.connect(self.show_loaded_edi_files)
        status_bar.addPermanentWidget(self.show_loaded_files_button)

    def select_edi_files(self) -> None:
        """
        Select EDI files and replace the loaded data after a successful read.

        :return: None
        :rtype: NoneType

        """
        file_paths, _ = QFileDialog.getOpenFileNames(
            self, "Select EDI Files", "", "EDI Files (*.edi)"
        )
        if not file_paths:
            return

        try:
            data, sources = load_edi_files(file_paths=file_paths)
        except ValueError as error:
            QMessageBox.warning(self, "Could not load EDI files", str(error))
            return

        self.data = data
        self.sources = sources
        # A new selection has new row IDs, so the previous edits no longer apply.
        self.excluded_rows.clear()
        self.edit_button.setChecked(False)
        self.statusBar().showMessage(
            f"Loaded {len(sources)} EDI file(s) and {len(data)} frequency rows"
        )
        self.show_loaded_files_button.setEnabled(True)
        self.component_selector.setEnabled(True)
        self.edit_button.setEnabled(True)
        self.reset_axis_button.setEnabled(True)
        self.show_sounding_curves()
        self.canvas.setFocus()

    def show_sounding_curves(self) -> None:
        """
        Draw the selected sounding curves in the main window.

        :return: None
        :rtype: NoneType

        """
        for axis in self.figure.axes:
            axis.remove()
        self.plot_points = plot_sounding_curves(
            frequency_data=self.data,
            figure=self.figure,
            components=self.component_selector.currentData(),
        )
        self.plot_toolbar.update()
        self.plot_prompt.hide()
        self.plot_toolbar.show()
        self.canvas.show()
        self.update_visible_points()

    def on_plot_click(self, event: MouseEvent) -> None:
        """
        Exclude a source row with left-click or undo an exclusion with right-click.

        :param event: Matplotlib mouse event from the sounding curves canvas.
        :type event: MouseEvent
        :return: None
        :rtype: NoneType

        """
        if not self.edit_button.isChecked():
            return

        # Leave mouse events to pan or zoom while either toolbar mode is active.
        # Ignore the second click of a double-click so it cannot apply another edit.
        if event.dblclick or self.plot_toolbar.mode:
            return

        # Right-click undoes the last edit in this view. Only left-click can hide a point.
        if event.button == MouseButton.RIGHT:
            self.undo_point_exclusion()
            return
        if event.button != MouseButton.LEFT:
            return

        # Use the component codes from the dropdown to look up this view's history.
        pair = self.component_selector.currentData()
        excluded = self.excluded_rows.get(pair, [])
        closest_row = None
        # Start at infinity so the first point within the click radius becomes a candidate.
        closest_distance = float("inf")
        for scatter, (row_ids, _) in self.plot_points.items():
            if scatter.axes is not event.inaxes:
                continue
            hit, details = scatter.contains(event)
            if not hit:
                continue

            # Scatter indices refer to visible offsets after filtering excluded rows.
            indices = details["ind"]
            offsets = scatter.get_offsets()[indices]
            # Compare distances in screen pixels because the two axes use different scales.
            pixels = scatter.get_offset_transform().transform(offsets)
            distances = ((pixels - (event.x, event.y)) ** 2).sum(axis=1)
            nearest = distances.argmin()
            if distances[nearest] < closest_distance:
                closest_distance = distances[nearest]
                visible_rows = row_ids[~np.isin(element=row_ids, test_elements=excluded)]
                closest_row = int(visible_rows[indices[nearest]])

        # A single click can hit several markers. Exclude only the closest source row.
        if closest_row is not None:
            self.excluded_rows.setdefault(pair, []).append(closest_row)
            self.update_visible_points()

    def undo_point_exclusion(self) -> None:
        """
        Restore the most recent exclusion and fit the axes to the visible points.

        :return: None
        :rtype: NoneType

        """
        excluded = self.excluded_rows.get(self.component_selector.currentData())
        if self.edit_button.isChecked() and excluded:
            excluded.pop()
            self.update_visible_points()
            self.reset_axis_limits()

    def update_visible_points(self) -> None:
        """
        Apply the active pair's exclusions without changing the plot limits.

        :return: None
        :rtype: NoneType

        """
        pair = self.component_selector.currentData()
        excluded = self.excluded_rows.get(pair, [])
        # Filter the saved offsets without changing the DataFrame or resetting the zoom.
        for scatter, (row_ids, offsets) in self.plot_points.items():
            visible = ~np.isin(element=row_ids, test_elements=excluded)
            scatter.set_offsets(offsets[visible])
        self.update_editing_controls()
        self.canvas.draw_idle()

    def update_editing_controls(self) -> None:
        """
        Show the current editing mode and enable undo when this view has an exclusion.

        :return: None
        :rtype: NoneType

        """
        editing = self.edit_button.isChecked()
        pair = self.component_selector.currentData()
        self.edit_button.setText("End Editing" if editing else "Start Editing")
        self.undo_button.setEnabled(editing and bool(self.excluded_rows.get(pair)))

    def reset_axis_limits(self) -> None:
        """
        Fit the sounding curve axes to the visible points in the active view.

        :return: None
        :rtype: NoneType

        """
        axes = self.figure.axes
        if not any(len(scatter.get_offsets()) for scatter in self.plot_points):
            return

        # relim clears the previous bounds but skips scatter collections.
        for axis in axes:
            axis.relim()
            for scatter in axis.collections:
                axis.update_datalim(xys=scatter.get_offsets())

        # Update both panels' data limits before fitting their shared frequency axis.
        for axis in axes:
            axis.autoscale(enable=True)
        self.plot_toolbar.update()
        self.canvas.draw_idle()

    def show_loaded_edi_files(self) -> None:
        """
        Display the names of the EDI files in the current selection.

        :return: None
        :rtype: NoneType

        """
        dialog = QDialog(parent=self)
        dialog.setWindowTitle("Loaded EDI Files")
        dialog.resize(320, 240)
        file_list = QListWidget(parent=dialog)
        file_list.addItems(list(self.sources))
        layout = QVBoxLayout(dialog)
        layout.addWidget(file_list)
        dialog.exec_()
        dialog.deleteLater()


def main() -> int:
    """
    Open the EDI Merger and run the Qt event loop.

    :return: Exit status from the Qt event loop.
    :rtype: int

    """
    app = QApplication(sys.argv)
    window = EDIMergerWindow()
    window.show()
    return app.exec_()


if __name__ == "__main__":
    sys.exit(main())
