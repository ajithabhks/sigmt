from pathlib import Path

from PyQt5.QtGui import QIcon


def get_app_icon() -> QIcon:
    """
    Load the SigMT icon from the installed package directory.

    :return: SigMT application icon
    :rtype: QIcon

    """
    icon_path = Path(__file__).resolve().parents[2] / "images" / "sigmt.ico"
    return QIcon(str(icon_path))
