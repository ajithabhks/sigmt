"""
Shared named constants for SigMT.

Keep values here instead of repeating inline literals across the code base.
"""

from enum import Enum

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


class Instrument(str, Enum):
    """
    Supported acquisition instruments.

    The value is the spelling stored in ``setup.yaml`` (``interface``). Lookup
    ignores case, so ``Instrument('metronix')`` works too and callers do not
    need to keep a second lowercase spelling around.
    """

    METRONIX = 'Metronix'
    PHOENIX = 'Phoenix'

    def __str__(self) -> str:
        # Print as the stored spelling (e.g. in f-strings and error messages).
        return self.value

    @classmethod
    def _missing_(cls, value):
        if isinstance(value, str):
            for member in cls:
                if member.value.lower() == value.lower():
                    return member
        return None


class ProcessingMode(str, Enum):
    """
    Which MT responses a project processes.

    Members are ``str`` subclasses whose values match what older ``setup.yaml``
    files already store, so they compare equal to the plain strings.
    """

    MT_TIPPER = 'MT + Tipper'
    MT_ONLY = 'MT Only'
    TIPPER_ONLY = 'Tipper Only'
