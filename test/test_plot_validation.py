import sys
import unittest
from pathlib import Path

import numpy as np
import xarray as xr

# Allow running this test directly from PyCharm without installing SigMT.
project_root = str(Path(__file__).resolve().parents[1])
if project_root not in sys.path:
    sys.path.insert(0, project_root)

from sigmt.gui.common.plot_validation import validate_plot_dataset, validate_plot_variable


class PlotValidationTests(unittest.TestCase):
    def setUp(
        self,
    ) -> None:
        """
        Create a synthetic band-averaged dataset.

        :return: None
        :rtype: NoneType

        """
        self.dataset = xr.Dataset(
            data_vars={
                "coh_ex": (("time_window", "frequency"), [[0.8, np.nan], [0.9, 0.7]]),
                "zxy": (("time_window", "frequency"), [[1 + 2j, 3j], [2j, 1 - 1j]]),
                "alpha_h": (("frequency", "time_window"), [[0.0, 10.0], [20.0, -10.0]]),
            },
            coords={"frequency": [1.0, 0.1], "time_window": [0, 1]},
        )

    def test_valid_dataset(
        self,
    ) -> None:
        """
        Accept valid coordinates, complex transfer functions and missing samples.

        :return: None
        :rtype: NoneType

        """
        self.assertIs(validate_plot_dataset(dataset=self.dataset), self.dataset)
        validate_plot_variable(dataset=self.dataset, key="coh_ex")
        validate_plot_variable(dataset=self.dataset, key="zxy", allow_complex=True)
        validate_plot_variable(dataset=self.dataset, key="alpha_h")

    def test_invalid_coordinates(
        self,
    ) -> None:
        """
        Reject missing, empty or invalid coordinates.

        :return: None
        :rtype: NoneType

        """
        cases = (
            (None, "dataset is required"),
            (self.dataset.drop_vars(names="frequency"), "missing the 'frequency'"),
            (self.dataset.drop_vars(names="time_window"), "missing the 'time_window'"),
            (self.dataset.isel(frequency=slice(0, 0)), "'frequency' coordinate is empty"),
            (self.dataset.isel(time_window=slice(0, 0)), "'time_window' coordinate is empty"),
            (self.dataset.assign_coords(frequency=[1.0, 1.0]), "must be unique"),
            (self.dataset.assign_coords(frequency=[1.0, np.nan]), "finite real numbers"),
            (self.dataset.assign_coords(frequency=[1.0, 0.0]), "must be positive"),
            (self.dataset.assign_coords(frequency=["a", "b"]), "finite real numbers"),
        )
        for dataset, message in cases:
            with self.subTest(message=message):
                with self.assertRaisesRegex(ValueError, message):
                    validate_plot_dataset(dataset=dataset)

    def test_invalid_variables(
        self,
    ) -> None:
        """
        Reject missing variables, incorrect dimensions and unsupported data types.

        :return: None
        :rtype: NoneType

        """
        cases = (
            (self.dataset, "alpha_e", False, "missing"),
            (self.dataset.assign(coh_ex=1.0), "coh_ex", False, "dimensions"),
            (self.dataset.assign(zxy=self.dataset.zxy.isel(time_window=0)), "zxy", True,
             "dimensions"),
            (self.dataset, "zxy", False, "real numeric"),
            (self.dataset.assign(coh_ex=self.dataset.coh_ex.astype(str)), "coh_ex", False,
             "real numeric"),
        )
        for dataset, key, allow_complex, message in cases:
            with self.subTest(key=key, message=message):
                with self.assertRaisesRegex(ValueError, message):
                    validate_plot_variable(
                        dataset=dataset,
                        key=key,
                        allow_complex=allow_complex,
                    )


if __name__ == "__main__":
    unittest.main()
