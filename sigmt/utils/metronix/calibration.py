"""
Calibration of Metronix magnetic coils.
"""
import numpy as np
from scipy.interpolate import interp1d


class MetronixCalibration:
    """
    Calibrate Metronix magnetic field spectra.
    """

    def __init__(
            self,
            xfft: np.ndarray,
            fft_freqs: np.ndarray,
            sensor_type: str,
            chopper_status: str,
            calibration_data: np.ndarray,
    ) -> None:
        """
        Initialize and calibrate the magnetic field spectra.

        :param xfft: FFT values of shape (number of frequencies, number of windows).
        :type xfft: np.ndarray
        :param fft_freqs: One-dimensional array of FFT frequencies in Hz.
        :type fft_freqs: np.ndarray
        :param sensor_type: Sensor type, either MFS06, MFS06e or MFS07e.
        :type sensor_type: str
        :param chopper_status: Either 'chopper_on' or 'chopper_off'.
        :type chopper_status: str
        :param calibration_data: Calibration table with frequency, magnitude and phase columns.
        :type calibration_data: np.ndarray
        :return: None
        :rtype: NoneType

        """
        self.calibrated_data = None
        self.xfft = xfft
        self.fft_freqs = fft_freqs
        self.sensor_type = sensor_type
        self.chopper_status = chopper_status
        self.calibration_data = calibration_data
        self.perform_calibration()

    def perform_calibration(
            self,
    ) -> None:
        """
        Select the calibration parameters for the specified sensor type.

        :return: None
        :rtype: NoneType

        """
        if self.sensor_type in ('MFS06', 'MFS06e'):
            self.mfs06e()
        elif self.sensor_type == 'MFS07e':
            self.mfs07e()
        else:
            raise ValueError(
                f"Unsupported Metronix sensor type: {self.sensor_type!r}. "
                "Expected one of 'MFS06', 'MFS06e', or 'MFS07e'."
            )

    def mfs06e(
            self,
    ) -> None:
        """
        Calibrate MFS06 and MFS06e sensors using their low-frequency response parameters.

        :return: None
        :rtype: NoneType

        """
        self._calibrate_sensor(
            theoretical_cutoff=0.1,
            phase_constant=4.0,
            theoretical_sensitivity=0.2,
        )

    def mfs07e(
            self,
    ) -> None:
        """
        Calibrate MFS07e sensors using their low-frequency response parameters.

        :return: None
        :rtype: NoneType

        """
        self._calibrate_sensor(
            theoretical_cutoff=0.4,
            phase_constant=32.0,
            theoretical_sensitivity=0.02,
        )

    def _calibrate_sensor(
            self,
            theoretical_cutoff: float,
            phase_constant: float,
            theoretical_sensitivity: float,
    ) -> None:
        """
        Apply measured and, when the chopper is on, theoretical calibration responses.

        :param theoretical_cutoff: Frequency below which the theoretical response is used, in Hz.
        :type theoretical_cutoff: float
        :param phase_constant: Sensor-specific constant in the theoretical phase formula.
        :type phase_constant: float
        :param theoretical_sensitivity: Low-frequency sensor sensitivity in V/(nT*Hz).
        :type theoretical_sensitivity: float
        :return: None
        :rtype: NoneType

        """
        if self.chopper_status not in ('chopper_on', 'chopper_off'):
            raise ValueError(f"Unsupported chopper status: {self.chopper_status!r}.")

        calibration_frequencies = self.calibration_data[:, 0]
        measured_magnitude = calibration_frequencies * self.calibration_data[:, 1]
        measured_phase = np.radians(self.calibration_data[:, 2])
        measured_response = (
            measured_magnitude * np.cos(measured_phase)
            + 1j * measured_magnitude * np.sin(measured_phase)
        ) * 1000

        interpolate_response = interp1d(
            x=calibration_frequencies,
            y=measured_response,
            kind='linear',
            fill_value='extrapolate',
        )
        frequency_response = interpolate_response(self.fft_freqs)

        if self.chopper_status == 'chopper_on':
            low_frequency_mask = self.fft_freqs < theoretical_cutoff
            low_frequencies = self.fft_freqs[low_frequency_mask]
            theoretical_magnitude = theoretical_sensitivity * low_frequencies
            theoretical_phase = np.arctan2(phase_constant, low_frequencies)
            frequency_response[low_frequency_mask] = (
                theoretical_magnitude * np.cos(theoretical_phase)
                + 1j * theoretical_magnitude * np.sin(theoretical_phase)
            ) * 1000
            # Preserve the existing DC response convention without modifying nonzero bins.
            frequency_response[self.fft_freqs == 0] = 1 + 1j

        # Apply the same response to every time window at each frequency.
        self.calibrated_data = self.xfft / frequency_response[:, np.newaxis]
