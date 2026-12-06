"""
Identify retained component estimates and detect duplicate frequencies.
"""

from typing import Dict, List, Tuple

import numpy as np
import pandas as pd


def get_retained_component_mask(
    data: pd.DataFrame,
    component: str,
    excluded_rows: List[int],
) -> pd.Series:
    """
    Identify source rows with a retained estimate for a component.

    :param data: Response table indexed by source row ID.
    :type data: pd.DataFrame
    :param component: Component column prefix.
    :type component: str
    :param excluded_rows: Source row IDs excluded for this component.
    :type excluded_rows: List[int]
    :return: Boolean mask aligned to the response table.
    :rtype: pd.Series

    """
    frequency = data["frequency_hz"]
    valid_frequency = np.isfinite(frequency) & (frequency > 0)
    real = data[f"{component}_r"]
    imag = data[f"{component}_i"]
    if component.startswith("z"):
        # Impedance requires both parts and a nonzero magnitude to appear in the plot.
        valid_values = np.isfinite(real) & np.isfinite(imag) & ((real != 0) | (imag != 0))
    else:
        # The real and imaginary tipper panels can display each part independently.
        valid_values = np.isfinite(real) | np.isfinite(imag)
    return valid_frequency & valid_values & ~data.index.isin(excluded_rows)


def find_duplicate_frequencies(
    data: pd.DataFrame,
    excluded_by_component: Dict[str, List[int]],
) -> List[Tuple[float, str, int]]:
    """
    Find exact frequencies with more than one retained estimate of a component.

    :param data: Response table indexed by source row ID.
    :type data: pd.DataFrame
    :param excluded_by_component: Component codes in display order and their excluded row IDs.
    :type excluded_by_component: Dict[str, List[int]]
    :return: Duplicate groups in component order, with descending frequencies per component.
    :rtype: List[Tuple[float, str, int]]

    """
    frequency = data["frequency_hz"]
    duplicates = []
    for component, excluded in excluded_by_component.items():
        retained = get_retained_component_mask(
            data=data, component=component, excluded_rows=excluded
        )
        counts = frequency[retained].value_counts(sort=False).sort_index(ascending=False)
        duplicates.extend(
            (float(freq), component, int(count)) for freq, count in counts.items() if count > 1
        )
    return duplicates
