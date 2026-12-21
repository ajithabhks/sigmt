"""
Regression tests for signal processing operations.
"""
import unittest

import numpy as np

from sigmt.core.sigproc import do_fft


class SignalProcessingTests(unittest.TestCase):
    """
    Verify FFT frequency labels and retained spectral values.
    """

    def test_fft_frequency_bins(
            self,
    ) -> None:
        """
        Check that each retained FFT spectrum is labelled with its correct frequency.

        :return: None
        :rtype: NoneType

        """
        for fft_length, fs in ((8, 8.0), (128, 512.0), (1024, 32.0), (9, 18.0)):
            with self.subTest(fft_length=fft_length, fs=fs):
                t = np.arange(fft_length) / fs
                ts = np.column_stack((np.sin(2 * np.pi * fs / fft_length * t), t))

                frequencies, spectra = do_fft(ts=ts, fs=fs, fft_length=fft_length)

                n_bins = fft_length // 2
                expected_frequencies = np.arange(n_bins) * fs / fft_length
                expected_spectra = np.fft.fft(
                    a=ts * np.hanning(M=fft_length)[:, np.newaxis],
                    n=fft_length,
                    axis=0,
                )[:n_bins, :]

                self.assertEqual(frequencies.shape, (n_bins,))
                self.assertEqual(spectra.shape, (n_bins, 2))
                np.testing.assert_allclose(actual=frequencies, desired=expected_frequencies)
                np.testing.assert_array_equal(actual=spectra, desired=expected_spectra)
                self.assertLess(frequencies[-1], fs / 2)


if __name__ == '__main__':
    unittest.main()
