"""
This is the first landing window for the SigMT
"""

import json
import sys
from functools import partial

from packaging.utils import parse_sdist_filename, parse_wheel_filename
from packaging.version import Version
from PyQt5.QtCore import QEvent, QObject, Qt, QTimer, QUrl
from PyQt5.QtNetwork import QNetworkAccessManager, QNetworkReply, QNetworkRequest
from PyQt5.QtWidgets import (
    QApplication,
    QDialog,
    QLabel,
    QMainWindow,
    QMenuBar,
    QMessageBox,
    QPushButton,
    QVBoxLayout,
)

from sigmt.__version__ import __version__
from sigmt.constants import Instrument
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
        self.update_network = QNetworkAccessManager(self)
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
        menu_bar = QMenuBar(self)
        file_menu = menu_bar.addMenu('&File')
        exit_action = file_menu.addAction('E&xit')
        exit_action.triggered.connect(self.close)
        help_menu = menu_bar.addMenu('&Help')
        self.check_updates_action = help_menu.addAction('Check for Updates')
        self.check_updates_action.triggered.connect(self.check_for_updates)
        layout.setMenuBar(menu_bar)


        layout.addStretch()
        # Add a welcome message label
        welcome_label = QLabel("Welcome to <b>SigMT</b>!", self)
        layout.addWidget(welcome_label, alignment=Qt.AlignHCenter)

        layout.addSpacing(50)

        select_label = QLabel("Select Instrument:", self)
        layout.addWidget(select_label, alignment=Qt.AlignHCenter)

        self.metronix_button = QPushButton(Instrument.METRONIX.title(), self)
        self.phoenix_button = QPushButton(f' {Instrument.PHOENIX.title()} MTU-5C ', self)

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

    def check_for_updates(
        self,
    ) -> None:
        """
        Request SigMT release information from PyPI without blocking the window.

        :return: None
        :rtype: NoneType

        """
        self.check_updates_action.setEnabled(False)
        request = QNetworkRequest(url=QUrl('https://pypi.org/simple/sigmt/'))
        request.setRawHeader(b'Accept', b'application/vnd.pypi.simple.v1+json')
        reply = self.update_network.get(request)

        timeout = QTimer(reply)
        timeout.setSingleShot(True)
        timeout.timeout.connect(reply.abort)
        reply.finished.connect(timeout.stop)
        reply.finished.connect(lambda: self.show_update_result(reply=reply))
        reply.finished.connect(reply.deleteLater)
        timeout.start(5000)

    def show_update_result(
        self,
        reply: QNetworkReply,
    ) -> None:
        """
        Report whether PyPI has a newer stable SigMT release.

        :param reply: Completed PyPI request
        :type reply: QNetworkReply
        :return: None
        :rtype: NoneType

        """
        self.check_updates_action.setEnabled(True)
        if not self.isVisible():
            return

        title = 'SigMT Updates'
        try:
            if reply.error() != QNetworkReply.NoError:
                raise ValueError('PyPI request failed')
            distributions = json.loads(bytes(reply.readAll()))['files']
            stable_versions = []
            for distribution in distributions:
                if distribution.get('yanked', False):
                    continue
                filename = distribution['filename']
                try:
                    if filename.endswith('.whl'):
                        _, version, _, _ = parse_wheel_filename(filename=filename)
                    else:
                        _, version = parse_sdist_filename(filename=filename)
                except ValueError:
                    continue
                if not version.is_prerelease:
                    stable_versions.append(version)
            latest_version = max(stable_versions)
        except (AttributeError, KeyError, TypeError, ValueError):
            QMessageBox.warning(
                self,
                title,
                'Could not check for updates. Check your internet connection or try again later.',
            )
            return

        if latest_version > Version(version=__version__):
            command = 'pip install --upgrade sigmt'
            dialog = QMessageBox(parent=self)
            dialog.setIcon(QMessageBox.Information)
            dialog.setWindowTitle(title)
            dialog.setText(
                f'SigMT {latest_version} is available. You have SigMT {__version__}.\n\n'
                'Run this command in the environment where you installed SigMT.\n\n'
                f'{command}'
            )
            dialog.setStandardButtons(QMessageBox.Ok)
            dialog.setDefaultButton(QMessageBox.Ok)
            copy_button = dialog.addButton('Copy Command', QMessageBox.ActionRole)
            dialog.exec_()
            if dialog.clickedButton() is copy_button:
                QApplication.clipboard().setText(command)
        else:
            message = f'You are up to date. Installed version: {__version__}.'
            QMessageBox.information(self, title, message)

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
