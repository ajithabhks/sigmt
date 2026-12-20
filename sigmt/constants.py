"""
Shared named constants for SigMT.

Keep values here instead of repeating inline literals across the code base.
"""

from enum import StrEnum

# --- Unit conversions -------------------------------------------------------
METRES_PER_KILOMETRE = 1000
MILLIVOLTS_PER_VOLT = 1000

# Metronix headers store latitude and longitude in milliarcseconds.
MILLIARCSEC_PER_ARCSEC = 1000
ARCSEC_PER_ARCMIN = 60
ARCMIN_PER_DEGREE = 60

# Metronix headers store elevation in centimetres.
CENTIMETRES_PER_METRE = 100

# --- Processing defaults ----------------------------------------------------
# Percentage of overlap between consecutive time windows.
DEFAULT_OVERLAP_PERCENT = 50


class CaseInsensitiveStrEnum(StrEnum):
    """
    String enum whose lookup ignores case.

    ``Cls('metronix')`` and ``Cls('Metronix')`` both return the same member.
    Members are ``str``, so ``.lower()``, ``.upper()`` and ``.title()`` return
    the spelling a caller needs, and ``str(member)`` is the stored spelling.
    """

    @classmethod
    def _missing_(cls, value):
        if isinstance(value, str):
            for member in cls:
                if member.lower() == value.lower():
                    return member
        return None


class Instrument(CaseInsensitiveStrEnum):
    """
    Supported acquisition instruments.

    The member is spelled the way ``setup.yaml`` stores ``interface``
    (``'Metronix'``). Use ``.lower()`` where a lowercase name is required.
    """

    METRONIX = 'Metronix'
    PHOENIX = 'Phoenix'


class ProcessingMode(StrEnum):
    """
    Which MT responses a project processes.

    Members are ``str`` and equal the strings already stored in ``setup.yaml``.
    """

    MT_TIPPER = 'MT + Tipper'
    MT_ONLY = 'MT Only'
    TIPPER_ONLY = 'Tipper Only'
