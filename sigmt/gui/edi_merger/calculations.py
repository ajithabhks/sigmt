"""
Scientific computations for the EDI Merger.
"""

from typing import Tuple

import numpy as np


def get_res_phase(
    frequency_hz: np.ndarray,
    real: np.ndarray,
    imag: np.ndarray,
) -> Tuple[np.ndarray, np.ndarray]:
    """
    Calculate apparent resistivity and phase from complex impedance.

    :param frequency_hz: Positive frequencies in Hz for the impedance values.
    :type frequency_hz: np.ndarray
    :param real: Real part of the impedance component.
    :type real: np.ndarray
    :param imag: Imaginary part of the impedance component.
    :type imag: np.ndarray
    :return: Apparent resistivity in ohm-metres and phase in degrees.
    :rtype: Tuple[np.ndarray, np.ndarray]

    """
    resistivity = (0.2 / frequency_hz) * np.hypot(real, imag) ** 2
    phase = np.degrees(np.arctan2(imag, real))
    return resistivity, phase
