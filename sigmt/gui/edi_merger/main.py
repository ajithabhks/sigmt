import sys
from dataclasses import dataclass
from pathlib import Path
from typing import Dict, List, Tuple

import pandas as pd
from PyQt5.QtWidgets import (
    QApplication,
    QDialog,
    QFileDialog,
    QHBoxLayout,
    QLabel,
    QListWidget,
    QMessageBox,
    QPushButton,
    QVBoxLayout,
    QWidget,
)

from sigmt.utils.edi import edi_ops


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
    Load EDI responses with the same reader used by the legacy merger.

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
            # The legacy reader can leave its line index unset for a completely empty file.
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


class EDIMergerWindow(QWidget):
    """
    Main window for the standalone EDI Merger.
    """

    def __init__(self) -> None:
        """
        Create the window and its three workflow buttons.

        :return: None
        :rtype: NoneType

        """
        super().__init__()
        self.setWindowTitle("EDI Merger")
        self.setMinimumSize(320, 180)
        self.resize(420, 240)
        self.data = pd.DataFrame()
        self.sources: Dict[str, EDISource] = {}

        layout = QVBoxLayout(self)
        select_button = QPushButton("Select EDI Files")
        select_button.clicked.connect(self.select_edi_files)
        layout.addWidget(select_button)
        layout.addWidget(QPushButton("Edit Sounding Curves"))
        layout.addWidget(QPushButton("Save EDI File"))
        self.load_status = QLabel("No EDI files loaded")
        self.load_status.setWordWrap(True)
        self.show_loaded_files_button = QPushButton("Show Loaded EDI Files")
        self.show_loaded_files_button.setEnabled(False)
        self.show_loaded_files_button.clicked.connect(self.show_loaded_edi_files)
        status_layout = QHBoxLayout()
        status_layout.addWidget(self.load_status, stretch=1)
        status_layout.addWidget(self.show_loaded_files_button)
        layout.addLayout(status_layout)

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
        self.load_status.setText(
            f"Loaded {len(sources)} EDI file(s) and {len(data)} frequency rows"
        )
        self.show_loaded_files_button.setEnabled(True)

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
