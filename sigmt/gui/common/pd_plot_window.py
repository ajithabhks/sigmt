from typing import Optional

import numpy as np
import xarray as xr

from PyQt5.QtWidgets import (
    QApplication,
    QWidget,
    QVBoxLayout,
    QHBoxLayout,
    QLabel,
    QComboBox,
)
from matplotlib.backends.backend_qt5agg import (
    FigureCanvasQTAgg as FigureCanvas,
    NavigationToolbar2QT as NavigationToolbar,
)
from matplotlib.figure import Figure


class PolarizationDirectionWindow(QWidget):
    def __init__(
        self,
        dataset: Optional[xr.Dataset],
        parent: Optional[QWidget] = None,
    ) -> None:
        """
        Initialize the interactive polarization direction viewer.

        :param dataset: Band-averaged dataset to visualize
        :type dataset: Optional[xr.Dataset]
        :param parent: Optional parent widget
        :type parent: Optional[QWidget]
        :return: None
        :rtype: NoneType

        """
        super().__init__(parent)

        if dataset is None or "frequency" not in dataset:
            raise ValueError("dataset invalid or missing 'frequency'")

        if "alpha_h" not in dataset or "alpha_e" not in dataset:
            raise ValueError("dataset must contain 'alpha_h' and 'alpha_e'")

        self.dataset = dataset

        self.setWindowTitle("Polarization Direction Viewer")
        screen = self.screen() if hasattr(self, "screen") else QApplication.primaryScreen()
        if screen is None:
            screen = QApplication.primaryScreen()
        if screen is None:
            self.resize(1100, 800)
        else:
            available = screen.availableGeometry()
            self.resize(
                min(1100, int(available.width() * 0.9)),
                min(800, int(available.height() * 0.9)),
            )

        self.freq_label = QLabel("Frequency:")
        self.freq_combo = QComboBox()

        self.frequencies = self.dataset["frequency"].values
        for freq in self.frequencies:
            self.freq_combo.addItem(f"{freq:.6g} Hz", freq)

        self.freq_combo.currentIndexChanged.connect(self.update_plot)

        top_layout = QHBoxLayout()
        top_layout.addWidget(self.freq_label)
        top_layout.addWidget(self.freq_combo)
        top_layout.addStretch()

        self.figure = Figure(constrained_layout=True)
        self.canvas = FigureCanvas(figure=self.figure)
        self.toolbar = NavigationToolbar(canvas=self.canvas, parent=self)

        main_layout = QVBoxLayout()
        main_layout.addLayout(top_layout)
        main_layout.addWidget(self.toolbar)
        main_layout.addWidget(self.canvas)
        self.setLayout(main_layout)

        self.update_plot()

    def update_plot(
        self,
    ) -> None:
        """
        Redraw the polarization direction plots for the selected frequency.

        :return: None
        :rtype: NoneType

        """
        freq = self.freq_combo.currentData()
        data_for_freq = self.dataset.sel(frequency=freq)

        self.figure.clear()
        self.figure.suptitle(t=f"Polarization directions for {freq} Hz")

        ax1, ax2 = self.figure.subplots(nrows=2, ncols=1, sharex=True)

        time_array = np.arange(data_for_freq.coords["time_window"].size)
        yticks = np.arange(-90, 100, 20)

        alpha_h = np.asarray(a=data_for_freq["alpha_h"].values).ravel()
        alpha_e = np.asarray(a=data_for_freq["alpha_e"].values).ravel()

        ax1.scatter(x=time_array, y=alpha_h, s=20)
        ax1.set_ylim(bottom=-90, top=90)
        ax1.set_ylabel(ylabel=r"$\alpha_H$ (deg.)")
        ax1.set_yticks(ticks=yticks)
        ax1.grid(True, alpha=0.25)

        ax2.scatter(x=time_array, y=alpha_e, s=20)
        ax2.set_ylim(bottom=-90, top=90)
        ax2.set_ylabel(ylabel=r"$\alpha_E$ (deg.)")
        ax2.set_xlabel(xlabel="Time window")
        ax2.set_yticks(ticks=yticks)
        ax2.grid(True, alpha=0.25)

        self.canvas.draw()
