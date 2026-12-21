"""
Calibration of Metronix magnetic coils.
"""
import numpy as np
import scipy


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
        Apply measured calibration responses, using theoretical responses below
        the cutoff frequency when the chopper is on. Exclude the DC component.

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
        # Convert V/nT to mV/nT to match the FFT input in mV.
        measured_response = measured_magnitude * np.exp(1j * measured_phase) * 1000

        interpolate_response = scipy.interpolate.interp1d(
            x=calibration_frequencies,
            y=measured_response,
            kind='linear',
            fill_value='extrapolate',
        )
        non_dc_mask = self.fft_freqs != 0
        non_dc_frequencies = self.fft_freqs[non_dc_mask]
        frequency_response = interpolate_response(non_dc_frequencies)

        if self.chopper_status == 'chopper_on':
            low_frequency_mask = non_dc_frequencies < theoretical_cutoff
            low_frequencies = non_dc_frequencies[low_frequency_mask]
            theoretical_magnitude = theoretical_sensitivity * low_frequencies
            theoretical_phase = np.arctan2(phase_constant, low_frequencies)
            # Convert V/nT to mV/nT to match the FFT input in mV.
            frequency_response[low_frequency_mask] = (
                theoretical_magnitude * np.exp(1j * theoretical_phase) * 1000
            )

        # Calibrate only nonzero frequencies, leaving the DC component at zero.
        dtype = np.result_type(self.xfft, frequency_response)
        self.calibrated_data = np.zeros_like(a=self.xfft, dtype=dtype)
        self.calibrated_data[non_dc_mask] = (
            self.xfft[non_dc_mask] / frequency_response[:, np.newaxis]
        )
