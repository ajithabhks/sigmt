from typing import Optional

import numpy as np
import xarray as xr


def validate_plot_dataset(
    dataset: Optional[xr.Dataset],
) -> xr.Dataset:
    """
    Validate the coordinates required by the band-averaged plotting viewers.

    :param dataset: Band-averaged dataset to validate
    :type dataset: Optional[xr.Dataset]
    :return: Validated dataset, unchanged
    :rtype: xr.Dataset

    """
    if not isinstance(dataset, xr.Dataset):
        raise ValueError("A band-averaged dataset is required.")

    for coord in ("frequency", "time_window"):
        if coord not in dataset.coords:
            raise ValueError(f"Dataset is missing the '{coord}' coordinate.")
        if dataset.coords[coord].dims != (coord,):
            raise ValueError(f"'{coord}' must be a one-dimensional coordinate.")
        if dataset.coords[coord].size == 0:
            raise ValueError(f"The '{coord}' coordinate is empty.")

    frequencies = dataset.coords["frequency"].values
    if frequencies.dtype.kind not in "iuf" or not np.all(a=np.isfinite(frequencies)):
        raise ValueError("Frequency coordinates must contain finite real numbers.")
    if np.any(a=frequencies <= 0):
        raise ValueError("Frequency coordinates must be positive.")
    if np.unique(ar=frequencies).size != frequencies.size:
        raise ValueError("Frequency coordinates must be unique.")
    if "frequency" not in dataset.indexes:
        raise ValueError("The frequency coordinate must have an index.")

    return dataset


def validate_plot_variable(
    dataset: xr.Dataset,
    key: str,
    allow_complex: bool = False,
) -> None:
    """
    Validate a plotted variable without changing its values.

    :param dataset: Band-averaged dataset
    :type dataset: xr.Dataset
    :param key: Name of the variable to validate
    :type key: str
    :param allow_complex: Whether complex-valued data are supported
    :type allow_complex: bool
    :return: None
    :rtype: NoneType

    """
    if key not in dataset.data_vars:
        raise ValueError(f"Dataset is missing the '{key}' variable.")

    variable = dataset[key]
    if set(variable.dims) != {"time_window", "frequency"} or variable.ndim != 2:
        raise ValueError(f"'{key}' must have 'time_window' and 'frequency' dimensions.")

    numeric_kinds = "iufc" if allow_complex else "iuf"
    if variable.dtype.kind not in numeric_kinds:
        expected = "numeric" if allow_complex else "real numeric"
        raise ValueError(f"'{key}' must contain {expected} values.")
