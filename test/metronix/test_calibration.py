import sys
import unittest
from pathlib import Path

import numpy as np

# Allow running this test directly without installing SigMT.
project_root = str(Path(__file__).resolve().parents[2])
if project_root not in sys.path:
    sys.path.insert(0, project_root)

from sigmt.utils.metronix.calibration import MetronixCalibration


class MetronixCalibrationTests(unittest.TestCase):
    def setUp(self) -> None:
        self.fft_freqs = np.array([0.0, 0.05, 0.2, 1.0, 10.0])
        self.xfft = np.ones((len(self.fft_freqs), 2), dtype=complex)
        self.calibration_data = np.array(
            [
                [0.5, 5.0, 10.0],
                [10.0, 5.0, 10.0],
            ]
        )

    def test_mfs06_and_mfs06e_dispatch_to_mfs06e(self) -> None:
        cal_06 = MetronixCalibration(
            xfft=self.xfft,
            fft_freqs=self.fft_freqs,
            sensor_type="MFS06",
            chopper_status="chopper_on",
            calibration_data=self.calibration_data,
        )
        cal_06e = MetronixCalibration(
            xfft=self.xfft,
            fft_freqs=self.fft_freqs,
            sensor_type="MFS06e",
            chopper_status="chopper_on",
            calibration_data=self.calibration_data,
        )

        np.testing.assert_allclose(cal_06.calibrated_data, cal_06e.calibrated_data)
        # f = 0.05 Hz (< 0.1 Hz) uses theoretical MFS06e phase arctan2(4.0, f).
        expected_th = (
            0.2
            * 0.05
            * (np.cos(np.arctan2(4.0, 0.05)) + 1j * np.sin(np.arctan2(4.0, 0.05)))
            * 1000
        )
        np.testing.assert_allclose(
            cal_06e.calibrated_data[1], np.full(2, 1.0 / expected_th)
        )

    def test_mfs07e_dispatches_to_mfs07e(self) -> None:
        cal_06e = MetronixCalibration(
            xfft=self.xfft,
            fft_freqs=self.fft_freqs,
            sensor_type="MFS06e",
            chopper_status="chopper_on",
            calibration_data=self.calibration_data,
        )
        cal_07e = MetronixCalibration(
            xfft=self.xfft,
            fft_freqs=self.fft_freqs,
            sensor_type="MFS07e",
            chopper_status="chopper_on",
            calibration_data=self.calibration_data,
        )

        # f = 0.05 Hz and 0.2 Hz (< 0.4 Hz) use theoretical MFS07e phase arctan2(32.0, f).
        for idx, freq in ((1, 0.05), (2, 0.2)):
            expected_th = (
                0.2
                * freq
                * (np.cos(np.arctan2(32.0, freq)) + 1j * np.sin(np.arctan2(32.0, freq)))
                * 1000
            )
            np.testing.assert_allclose(
                cal_07e.calibrated_data[idx], np.full(2, 1.0 / expected_th)
            )
            self.assertFalse(
                np.allclose(cal_07e.calibrated_data[idx], cal_06e.calibrated_data[idx])
            )

    def test_chopper_off_all_supported_sensors(self) -> None:
        fft_freqs = self.fft_freqs[1:]
        xfft = self.xfft[1:]
        results = {}
        for sensor_type in ("MFS06", "MFS06e", "MFS07e"):
            with self.subTest(sensor_type=sensor_type):
                cal = MetronixCalibration(
                    xfft=xfft,
                    fft_freqs=fft_freqs,
                    sensor_type=sensor_type,
                    chopper_status="chopper_off",
                    calibration_data=self.calibration_data,
                )
                self.assertEqual(cal.calibrated_data.shape, xfft.shape)
                self.assertTrue(np.all(np.isfinite(cal.calibrated_data)))
                results[sensor_type] = cal.calibrated_data
        np.testing.assert_allclose(results["MFS06"], results["MFS06e"])
        np.testing.assert_allclose(results["MFS06e"], results["MFS07e"])

    def test_unsupported_sensor_type_raises_value_error(self) -> None:
        with self.assertRaisesRegex(ValueError, "Unsupported Metronix sensor type"):
            MetronixCalibration(
                xfft=self.xfft,
                fft_freqs=self.fft_freqs,
                sensor_type="UNKNOWN",
                chopper_status="chopper_on",
                calibration_data=self.calibration_data,
            )


if __name__ == "__main__":
    unittest.main()
