import sys

from PyQt5.QtWidgets import QApplication, QPushButton, QVBoxLayout, QWidget


class EDIMergerWindow(QWidget):
    """
    Main window for the standalone EDI Merger.
    """

    def __init__(self) -> None:
        """
        Create the window and its three workflow buttons.

        :return: None
        :rtype: None

        """
        super().__init__()
        self.setWindowTitle("EDI Merger")
        self.setMinimumSize(320, 180)
        self.resize(420, 240)

        layout = QVBoxLayout(self)
        layout.addWidget(QPushButton("Select EDI Files"))
        layout.addWidget(QPushButton("Edit Sounding Curves"))
        layout.addWidget(QPushButton("Save EDI File"))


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
