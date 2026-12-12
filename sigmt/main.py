"""
This is the first landing window for the SigMT
"""

import sys
from functools import partial

from PyQt5.QtCore import QEvent, QObject, Qt
from PyQt5.QtWidgets import QApplication, QPushButton, QDialog, QVBoxLayout, QLabel, QMainWindow

from sigmt.gui.metronix import metronix
from sigmt.gui.common.icons import get_app_icon
from sigmt.gui.phoenix import phoenix

if hasattr(Qt, 'AA_EnableHighDpiScaling'):
    QApplication.setAttribute(Qt.AA_EnableHighDpiScaling, True)

if hasattr(Qt, 'AA_UseHighDpiPixmaps'):
    QApplication.setAttribute(Qt.AA_UseHighDpiPixmaps, True)


class Welcome(QDialog):
    """
    Design of the welcome page. User can select the instrument based processing.
    """

    def __init__(self) -> None:
        """
        Constructor
        """
        super().__init__()
        self.metronix_button = None
        self.phoenix_button = None
        self.main_window: QMainWindow | None = None
        self.init_ui()

    def init_ui(self) -> None:
        """
        Initial interface design

        :return: None
        """
        self.setWindowTitle('Welcome to SigMT | A Tool for Magnetotelluric Data Processing')
        self.setWindowIcon(get_app_icon())
        self.setGeometry(100, 100, 500, 500)
        layout = QVBoxLayout()

        layout.addStretch()
        # Add a welcome message label
        welcome_label = QLabel("Welcome to <b>SigMT</b>!", self)
        layout.addWidget(welcome_label, alignment=Qt.AlignHCenter)

        layout.addSpacing(50)

        select_label = QLabel("Select Instrument:", self)
        layout.addWidget(select_label, alignment=Qt.AlignHCenter)

        self.metronix_button = QPushButton('Metronix', self)
        self.phoenix_button = QPushButton(' Phoenix MTU-5C ', self)

        # Prevent default focus / highlight
        for btn in (self.metronix_button, self.phoenix_button):
            btn.setFocusPolicy(Qt.NoFocus)
            btn.setAutoDefault(False)

        layout.addWidget(self.metronix_button, alignment=Qt.AlignHCenter)
        layout.addWidget(self.phoenix_button, alignment=Qt.AlignHCenter)

        layout.addStretch()

        self.setLayout(layout)

        self.metronix_button.clicked.connect(self.open_metronix_main_window)
        self.phoenix_button.clicked.connect(self.open_phoenix_main_window)

    def open_metronix_main_window(self) -> None:
        """
        Open the Metronix processing window.

        :return: None
        :rtype: NoneType

        """
        self._open_instrument_window(window=metronix.MainWindow())

    def open_phoenix_main_window(self) -> None:
        """
        Open the Phoenix processing window.

        :return: None
        :rtype: NoneType

        """
        self._open_instrument_window(window=phoenix.MainWindow())

    def _open_instrument_window(
        self,
        window: QMainWindow,
    ) -> None:
        """
        Show an instrument window and hide the instrument picker.

        :param window: Instrument processing window
        :type window: QMainWindow
        :return: None
        :rtype: NoneType

        """
        self.main_window = window
        window.installEventFilter(self)
        window.setAttribute(Qt.WA_DeleteOnClose)
        window.destroyed.connect(partial(self._clear_instrument_window, window=window))
        window.show()
        self.hide()

    def _clear_instrument_window(
        self,
        window: QMainWindow,
    ) -> None:
        """
        Release the reference to a destroyed instrument window.

        :param window: Instrument processing window that was destroyed
        :type window: QMainWindow
        :return: None
        :rtype: NoneType

        """
        if self.main_window is window:
            self.main_window = None

    def eventFilter(
        self,
        watched: QObject,
        event: QEvent,
    ) -> bool:
        """
        Restore the instrument picker when the processing window closes.

        :param watched: Object receiving the event
        :type watched: QObject
        :param event: Event being delivered
        :type event: QEvent
        :return: Whether the event was handled by the filter
        :rtype: bool

        """
        if watched is self.main_window and event.type() == QEvent.Close:
            self.show()
        return super().eventFilter(watched, event)


def main() -> None:
    """
    Main Function

    :return: None
    """
    app = QApplication(sys.argv)
    app.setWindowIcon(get_app_icon())
    _ = app.font()
    entry = Welcome()
    entry.show()
    sys.exit(app.exec_())


if __name__ == '__main__':
    main()
