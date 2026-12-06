from typing import Optional, Tuple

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
from matplotlib.axes import Axes
from matplotlib.figure import Figure

from sigmt.core.colormaps import get_coherency_colormap
from sigmt.gui.common.plot_validation import validate_plot_dataset, validate_plot_variable

TF_OPTIONS = {
    "coh_ex": ["zxy", "zxx"],
    "coh_ey": ["zyx", "zyy"],
    "coh_hz": ["tzx", "tzy"],
}


class CoherencyPlotWindow(QWidget):
    def __init__(
        self,
        dataset: Optional[xr.Dataset],
        parent: Optional[QWidget] = None,
    ) -> None:
        """
        Initialize the interactive coherency viewer.

        :param dataset: Band-averaged dataset to visualize
        :type dataset: Optional[xr.Dataset]
        :param parent: Optional parent widget
        :type parent: Optional[QWidget]
        :return: None
        :rtype: NoneType

        """
        super().__init__(parent)

        dataset = validate_plot_dataset(dataset=dataset)

        self.dataset = dataset
        self.custom_colormap = get_coherency_colormap()

        self.coh_keys = []
        if "coh_ex" in dataset:
            self.coh_keys.append("coh_ex")
        if "coh_ey" in dataset:
            self.coh_keys.append("coh_ey")
        if "coh_hz" in dataset:
            self.coh_keys.append("coh_hz")

        if not self.coh_keys:
            raise ValueError("No coherency variables found in dataset")

        for coh_key in self.coh_keys:
            validate_plot_variable(dataset=dataset, key=coh_key)
            tf_keys = [key for key in TF_OPTIONS[coh_key] if key in dataset]
            if not tf_keys:
                raise ValueError(f"No valid TF components found in dataset for {coh_key}")
            for tf_key in tf_keys:
                validate_plot_variable(dataset=dataset, key=tf_key, allow_complex=True)

        self.setWindowTitle("Coherency Viewer")
        screen = self.screen() if hasattr(self, "screen") else QApplication.primaryScreen()
        if screen is None:
            screen = QApplication.primaryScreen()
        if screen is None:
            self.resize(1400, 800)
        else:
            available = screen.availableGeometry()
            self.resize(
                min(1400, int(available.width() * 0.9)),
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

        self.tf_selectors = {}
        for coh_key in self.coh_keys:
            label = QLabel(f"{coh_key}:")
            combo = QComboBox()

            for tf_key in TF_OPTIONS[coh_key]:
                if tf_key in dataset:
                    combo.addItem(tf_key)

            combo.currentIndexChanged.connect(self.update_plot)
            self.tf_selectors[coh_key] = combo

            top_layout.addSpacing(12)
            top_layout.addWidget(label)
            top_layout.addWidget(combo)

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

    @staticmethod
    def _clean_xy(
        x: np.ndarray,
        y: np.ndarray,
    ) -> Tuple[np.ndarray, np.ndarray]:
        """
        Flatten coordinate arrays and retain pairs of finite values.

        :param x: Real-coordinate values
        :type x: np.ndarray
        :param y: Imaginary-coordinate values
        :type y: np.ndarray
        :return: Filtered coordinate arrays
        :rtype: Tuple[np.ndarray, np.ndarray]

        """
        x = np.asarray(a=x).ravel()
        y = np.asarray(a=y).ravel()
        mask = np.isfinite(x) & np.isfinite(y)
        return x[mask], y[mask]

    @staticmethod
    def _set_square_equal(
        ax: Axes,
        x: np.ndarray,
        y: np.ndarray,
        pad_frac: float = 0.05,
    ) -> None:
        """
        Set square axes with equal coordinate scales and padded data limits.

        :param ax: Axes to configure
        :type ax: Axes
        :param x: Real-coordinate values
        :type x: np.ndarray
        :param y: Imaginary-coordinate values
        :type y: np.ndarray
        :param pad_frac: Fractional padding around the coordinate range
        :type pad_frac: float
        :return: None
        :rtype: NoneType

        """
        x, y = CoherencyPlotWindow._clean_xy(x=x, y=y)

        if x.size == 0:
            ax.set_box_aspect(aspect=1)
            ax.set_aspect(aspect="equal", adjustable="datalim")
            return

        xmin, xmax = x.min(), x.max()
        ymin, ymax = y.min(), y.max()

        xmid = 0.5 * (xmin + xmax)
        ymid = 0.5 * (ymin + ymax)

        half = max(xmax - xmin, ymax - ymin) / 2.0
        if half == 0:
            half = 1.0

        half *= (1.0 + pad_frac)

        ax.set_xlim(left=xmid - half, right=xmid + half)
        ax.set_ylim(bottom=ymid - half, top=ymid + half)
        ax.set_box_aspect(aspect=1)
        ax.set_aspect(aspect="equal", adjustable="box")

    def update_plot(
        self,
    ) -> None:
        """
        Redraw the coherency plots for the selected frequency.

        :return: None
        :rtype: NoneType

        """
        freq = self.freq_combo.currentData()
        data_for_freq = self.dataset.sel(frequency=freq)

        self.figure.clear()
        self.figure.suptitle(t=f"Coherency plots for {freq} Hz")
        num_coh = len(self.coh_keys)

        axes = self.figure.subplots(nrows=1, ncols=num_coh, squeeze=False)[0]

        for i, ax in enumerate(axes):
            coh_key = self.coh_keys[i]
            tf_component = self.tf_selectors[coh_key].currentText()

            x = data_for_freq[tf_component].real.values
            y = data_for_freq[tf_component].imag.values
            c = data_for_freq[coh_key].values

            sc = ax.scatter(
                x=x,
                y=y,
                c=c,
                cmap=self.custom_colormap,
                vmin=0,
                vmax=1,
                s=35,
                edgecolors="none",
            )

            ax.set_xlabel(xlabel=f"Real ({tf_component})", fontsize=11)
            ax.set_ylabel(ylabel=f"Imag ({tf_component})", fontsize=11)

            self._set_square_equal(ax=ax, x=x, y=y)

            cbar = self.figure.colorbar(mappable=sc, ax=ax, fraction=0.046, pad=0.04)
            cbar.set_label(label=coh_key, fontsize=11)

            ax.grid(True, alpha=0.25)

        self.canvas.draw()
