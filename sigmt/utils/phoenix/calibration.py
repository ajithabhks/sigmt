"""
Class for the Phoenix coil calibration

"""
from typing import Dict

import numpy as np
import scipy


class PhoenixCalibration:
    """
    Class to perform Phoenix specific calibration.
    """

    def __init__(
            self,
            xfft: np.ndarray,
            fft_freqs: np.ndarray,
            calibration_data: Dict
    ):
        """
        Constructor

        :param xfft: FFT values for the time series shape: (fft_length, nof_windows)
        :type xfft: np.ndarray
        :param fft_freqs: Frequencies for FFT values, 1D array.
        :type fft_freqs: np.ndarray
        :param calibration_data: Calibration data as dictionary
        :type calibration_data: Dict
        """
        self.calibrated_data = None
        self.xfft = xfft
        self.fft_freqs = fft_freqs
        self.calibration_data = calibration_data
        self.perform_calibration()

    def perform_calibration(
            self,
    ) -> None:
        """
        Calibrate nonzero FFT frequencies and set the DC component to zero.

        :return: None
        :rtype: NoneType

        """
        magnitude = np.array(self.calibration_data['magnitude'])
        phase = np.radians(self.calibration_data['phs_deg'])
        calibration = (magnitude * np.cos(phase)) + (1j * magnitude * np.sin(phase))
        interpolate_response = scipy.interpolate.interp1d(
            x=np.array(self.calibration_data['freq_Hz']),
            y=calibration,
            kind='linear',
            fill_value='extrapolate',
        )
        # Calibrate only nonzero frequencies, leaving the DC component at zero.
        non_dc_mask = self.fft_freqs != 0
        frequency_response = interpolate_response(self.fft_freqs[non_dc_mask])
        dtype = np.result_type(self.xfft, frequency_response)
        self.calibrated_data = np.zeros_like(a=self.xfft, dtype=dtype)
        self.calibrated_data[non_dc_mask] = (
            self.xfft[non_dc_mask] / frequency_response[:, np.newaxis]
        )
