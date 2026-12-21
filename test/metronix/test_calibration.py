"""
Test Metronix calibration and generate a diagnostic magnitude and phase figure.
"""
import sys
import unittest
from pathlib import Path

import numpy as np
from matplotlib.backends.backend_agg import FigureCanvasAgg
from matplotlib.figure import Figure

# Allow direct execution without installing SigMT.
project_root = str(Path(__file__).resolve().parents[2])
if project_root not in sys.path:
    sys.path.insert(0, project_root)

from sigmt.utils.metronix.cal_from_metronix_txt import read_calibration_metronix_txt
from sigmt.utils.metronix.calibration import MetronixCalibration
from sigmt.core.statistics import parzen


class MetronixCalibrationTests(unittest.TestCase):
    """
    Verify calibration using synthetic MFS06, MFS06e and MFS07e sensor responses.
    """

    def test_calibration_response(
            self,
    ) -> None:
        """
        Check measured and theoretical calibration responses and save their plots.

        :return: None
        :rtype: NoneType

        """
        test_dir = Path(__file__).resolve().parent
        figure = Figure(figsize=(13, 8), layout='constrained')
        FigureCanvasAgg(figure)
        axes = figure.subplots(nrows=2, ncols=2, sharex='col')
        figure.suptitle('Synthetic Metronix calibration curves', fontsize=16)

        sensor_settings = (
            (('MFS06', 'MFS06e'), 'synthetic_mfs06_calibration.txt', 0.1, 4.0, 0.2),
            (('MFS07e',), 'synthetic_mfs07e_calibration.txt', 0.4, 32.0, 0.02),
        )
        for column, (sensor_types, filename, cutoff, phase_constant, sensitivity) in enumerate(
                sensor_settings,
        ):
            tables = read_calibration_metronix_txt(filepath=test_dir / 'test_data' / filename)
            magnitude_axis, phase_axis = axes[:, column]
            magnitude_axis.set_title(' / '.join(sensor_types))
            low_frequencies = np.geomspace(1e-4, cutoff, num=150, endpoint=False)

            for chopper_status, color, marker, label in (
                ('chopper_on', '#1769aa', 'o', 'Chopper on'),
                ('chopper_off', '#bd4b15', 's', 'Chopper off'),
            ):
                calibration_data = tables[chopper_status]
                frequencies, magnitudes, phases = calibration_data.T
                measured_response = 1000 * frequencies * magnitudes * np.exp(
                    1j * np.deg2rad(phases)
                )

                # Check all measured points and every intervening midpoint.
                fft_freqs = np.empty(2 * frequencies.size - 1)
                fft_freqs[::2] = frequencies
                fft_freqs[1::2] = (frequencies[:-1] + frequencies[1:]) / 2
                expected_response = np.empty_like(fft_freqs, dtype=complex)
                expected_response[::2] = measured_response
                expected_response[1::2] = (
                    measured_response[:-1] + measured_response[1:]
                ) / 2

                if chopper_status == 'chopper_on':
                    # Check extrapolation when the first calibration point exceeds the cutoff.
                    if frequencies[0] > cutoff:
                        extrapolation_freqs = np.array([cutoff, (cutoff + frequencies[0]) / 2])
                        response_slope = (measured_response[1] - measured_response[0]) / (
                            frequencies[1] - frequencies[0]
                        )
                        extrapolated_response = measured_response[0] + response_slope * (
                            extrapolation_freqs - frequencies[0]
                        )
                        fft_freqs = np.concatenate((extrapolation_freqs, fft_freqs))
                        expected_response = np.concatenate(
                            (extrapolated_response, expected_response)
                        )
                    theoretical_response = 1000 * sensitivity * low_frequencies * np.exp(
                        1j * np.arctan2(phase_constant, low_frequencies)
                    )
                    fft_freqs = np.concatenate((low_frequencies, fft_freqs))
                    expected_response = np.concatenate(
                        (theoretical_response, expected_response)
                    )

                # Generate two windows of spectra with known complex magnetic field values.
                expected_spectra = np.linspace(1.0, 2.0, num=fft_freqs.size)[:, np.newaxis] * (
                    np.array([2 + 3j, 4 - 5j])
                )
                xfft = expected_spectra * expected_response[:, np.newaxis]

                for sensor_type in sensor_types:
                    with self.subTest(sensor_type=sensor_type, chopper_status=chopper_status):
                        calibration = MetronixCalibration(
                            xfft=xfft,
                            fft_freqs=fft_freqs,
                            sensor_type=sensor_type,
                            chopper_status=chopper_status,
                            calibration_data=calibration_data,
                        )
                        np.testing.assert_allclose(
                            actual=calibration.calibrated_data,
                            desired=expected_spectra,
                            rtol=1e-12,
                            atol=1e-12,
                        )
                        # Plot each sensor family once, using the recovered response.
                        if sensor_type == sensor_types[-1]:
                            actual_response = xfft[:, 0] / calibration.calibrated_data[:, 0]
                            if chopper_status == 'chopper_on':
                                low_response = actual_response[:low_frequencies.size]
                                magnitude_axis.loglog(
                                    low_frequencies,
                                    np.abs(low_response) / (1000 * low_frequencies),
                                    color='#4e555e', linestyle='--', label='SigMT theoretical',
                                )
                                phase_axis.semilogx(
                                    low_frequencies,
                                    np.angle(low_response, deg=True),
                                    color='#4e555e', linestyle='--',
                                )

                magnitude_axis.loglog(
                    frequencies, magnitudes, color=color, marker=marker,
                    markersize=3, linewidth=1.3, label=label,
                )
                phase_axis.semilogx(
                    frequencies, phases, color=color, marker=marker,
                    markersize=3, linewidth=1.3,
                )

            for axis in (magnitude_axis, phase_axis):
                axis.axvline(x=cutoff, color='#888888', linestyle=':')
                axis.grid(visible=True, which='both', alpha=0.25)
            magnitude_axis.set_ylabel('Sensitivity [V/(nT·Hz)]')
            phase_axis.set_ylabel('Phase [degrees]')
            phase_axis.set_xlabel('Frequency [Hz]')
            magnitude_axis.set_ylim(5e-7, 0.65)
            phase_axis.set_ylim(-230, 180)
            magnitude_axis.legend(loc='lower left')
            magnitude_axis.annotate(
                f'{cutoff:g} Hz cutoff', xy=(cutoff, sensitivity),
                xytext=(5, 8), textcoords='offset points',
            )

        # Keep generated plots out of the tracked test data and avoid blocking automated tests.
        output_dir = test_dir / '.cache'
        output_dir.mkdir(exist_ok=True)
        output_path = output_dir / 'calibration_response_plots.png'
        figure.savefig(fname=output_path, dpi=150, facecolor='white')
        self.assertTrue(output_path.is_file())
        print(f'Calibration response figure: {output_path}')

    def test_zero_dc_response(
            self,
    ) -> None:
        """
        Verify that a zero DC response does not contaminate band-averaged spectra.

        :return: None
        :rtype: NoneType

        """
        fft_freqs = np.array([0.0, 1.0, 1.5, 2.0])
        xfft = np.full((fft_freqs.size, 2), 2 + 4j)
        # This synthetic response extrapolates to exactly zero at DC.
        calibration_data = np.array([[1.0, 0.2, 0.0], [2.0, 0.2, 0.0]])
        expected_response = np.array([200.0, 300.0, 400.0])

        for sensor_type in ('MFS06', 'MFS06e', 'MFS07e'):
            for chopper_status in ('chopper_on', 'chopper_off'):
                with self.subTest(sensor_type=sensor_type, chopper_status=chopper_status):
                    with np.errstate(divide='raise', invalid='raise'):
                        calibrated_data = MetronixCalibration(
                            xfft=xfft,
                            fft_freqs=fft_freqs,
                            sensor_type=sensor_type,
                            chopper_status=chopper_status,
                            calibration_data=calibration_data,
                        ).calibrated_data
                        np.testing.assert_array_equal(
                            actual=calibrated_data[0], desired=np.zeros(2),
                        )
                        np.testing.assert_allclose(
                            actual=calibrated_data[1:],
                            desired=xfft[1:] / expected_response[:, np.newaxis],
                        )
                        weights = parzen(f=fft_freqs, ft=1.0, cr=0.4)
                        averaged_spectrum = np.sum(calibrated_data * weights, axis=0) / np.sum(
                            weights,
                        )
                        np.testing.assert_allclose(
                            actual=averaged_spectrum, desired=np.full(2, (2 + 4j) / 200),
                        )


if __name__ == '__main__':
    unittest.main()
