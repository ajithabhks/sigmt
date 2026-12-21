"""
Regression tests for Phoenix magnetic calibration.
"""
import json
import unittest
from pathlib import Path

import numpy as np
from matplotlib.backends.backend_agg import FigureCanvasAgg
from matplotlib.figure import Figure

from sigmt.core.statistics import parzen
from sigmt.utils.phoenix.calibration import PhoenixCalibration


class PhoenixCalibrationTests(unittest.TestCase):
    """
    Verify the Phoenix calibration response and safe DC handling.
    """

    def test_synthetic_calibration_response(
            self,
    ) -> None:
        """
        Recover known magnetic spectra at calibration frequencies and interpolated frequencies.

        :return: None
        :rtype: NoneType

        """
        fixture_path = (
            Path(__file__).parent / 'phoenix' / 'test_data' / 'synthetic_phoenix_calibration.json'
        )
        with fixture_path.open(mode='r', encoding='utf-8') as fixture:
            calibration_data = json.load(fixture)

        frequencies = np.array(calibration_data['freq_Hz'])
        magnitudes = np.array(calibration_data['magnitude'])
        phases = np.array(calibration_data['phs_deg'])
        self.assertEqual(calibration_data['num_records'], 75)
        self.assertEqual(frequencies.size, 75)
        self.assertEqual(magnitudes.shape, frequencies.shape)
        self.assertEqual(phases.shape, frequencies.shape)

        measured_response = magnitudes * np.exp(1j * np.deg2rad(phases))
        fft_freqs = np.empty(2 * frequencies.size - 1)
        fft_freqs[::2] = frequencies
        fft_freqs[1::2] = (frequencies[:-1] + frequencies[1:]) / 2
        expected_response = np.empty_like(fft_freqs, dtype=complex)
        expected_response[::2] = measured_response
        expected_response[1::2] = (measured_response[:-1] + measured_response[1:]) / 2

        expected_spectra = np.linspace(1.0, 2.0, num=fft_freqs.size)[:, np.newaxis] * (
            np.array([2 + 3j, 4 - 5j])
        )
        xfft = expected_spectra * expected_response[:, np.newaxis]

        calibrated_data = PhoenixCalibration(
            xfft=xfft,
            fft_freqs=fft_freqs,
            calibration_data=calibration_data,
        ).calibrated_data
        np.testing.assert_allclose(
            actual=calibrated_data,
            desired=expected_spectra,
            rtol=1e-12,
            atol=1e-12,
        )

        # Recover the complex calibration response from the calibrated FFT values.
        actual_response = xfft[:, 0] / calibrated_data[:, 0]
        figure = Figure(figsize=(9, 7), layout='constrained')
        FigureCanvasAgg(figure)
        magnitude_axis, phase_axis = figure.subplots(nrows=2, ncols=1, sharex=True)
        figure.suptitle('Synthetic Phoenix calibration response', fontsize=16)
        magnitude_axis.loglog(
            fft_freqs, np.abs(actual_response), color='#1769aa', label='SigMT interpolation',
        )
        magnitude_axis.loglog(
            frequencies, magnitudes, 'o', color='#bd4b15', markersize=3,
            label='Synthetic calibration data',
        )
        phase_axis.semilogx(
            fft_freqs, np.rad2deg(np.unwrap(np.angle(actual_response))), color='#1769aa',
        )
        phase_axis.semilogx(frequencies, phases, 'o', color='#bd4b15', markersize=3)
        magnitude_axis.set_ylabel('Magnitude (calibration file units)')
        phase_axis.set_ylabel('Phase [degrees]')
        phase_axis.set_xlabel('Frequency [Hz]')
        magnitude_axis.legend(loc='lower right')
        for axis in (magnitude_axis, phase_axis):
            axis.grid(visible=True, which='both', alpha=0.25)

        output_dir = fixture_path.parent.parent / '.cache'
        output_dir.mkdir(exist_ok=True)
        output_path = output_dir / 'phoenix_calibration_response.png'
        figure.savefig(fname=output_path, dpi=150, facecolor='white')
        self.assertTrue(output_path.is_file())
        print(f'Phoenix calibration response figure: {output_path}')

    def test_zero_dc_response(
            self,
    ) -> None:
        """
        Confirm that calibration and band averaging remain finite for a zero DC response.

        :return: None
        :rtype: NoneType

        """
        fft_freqs = np.array([0.0, 1.0, 1.5, 2.0])
        xfft = np.full((fft_freqs.size, 2), 2 + 4j)
        calibration_data = {
            'freq_Hz': [1.0, 2.0],
            'magnitude': [2.0, 4.0],
            'phs_deg': [0.0, 0.0],
        }

        with np.errstate(divide='raise', invalid='raise'):
            calibrated_data = PhoenixCalibration(
                xfft=xfft,
                fft_freqs=fft_freqs,
                calibration_data=calibration_data,
            ).calibrated_data

            np.testing.assert_array_equal(actual=calibrated_data[0], desired=np.zeros(2))
            np.testing.assert_allclose(
                actual=calibrated_data[1:],
                desired=xfft[1:] / np.array([2.0, 3.0, 4.0])[:, np.newaxis],
            )

            weights = parzen(f=fft_freqs, ft=1.0, cr=0.4)
            averaged_spectrum = np.sum(calibrated_data * weights, axis=0) / np.sum(weights)
            np.testing.assert_allclose(actual=averaged_spectrum, desired=np.full(2, 1 + 2j))


if __name__ == '__main__':
    unittest.main()
