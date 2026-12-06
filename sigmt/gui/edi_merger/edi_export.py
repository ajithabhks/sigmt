"""
Combine retained component estimates and write the merged EDI file.
"""

from pathlib import Path
from tempfile import NamedTemporaryFile
from typing import Dict, List, Optional, Tuple

import numpy as np
import pandas as pd

if __package__:
    from .data_checks import find_duplicate_frequencies, get_retained_component_mask
else:
    from data_checks import find_duplicate_frequencies, get_retained_component_mask


def prepare_export_data(
    data: pd.DataFrame,
    excluded_by_pair: Dict[Tuple[str, str], List[Tuple[int, Tuple[str, ...]]]],
    keep_first_duplicate: bool = False,
) -> Tuple[Optional[pd.DataFrame], List[Tuple[float, str, int]]]:
    """
    Prepare one export row per exact frequency after checking every component.

    :param data: Loaded EDI responses indexed by source row ID.
    :type data: pd.DataFrame
    :param excluded_by_pair: Point edit history for all sounding curve pairs.
    :type excluded_by_pair: Dict[Tuple[str, str], List[Tuple[int, Tuple[str, ...]]]]
    :param keep_first_duplicate: Keep the first retained estimate per frequency and component.
    :type keep_first_duplicate: bool
    :return: Merged responses, or None with the unresolved duplicate frequencies.
    :rtype: Tuple[Optional[pd.DataFrame], List[Tuple[float, str, int]]]

    """
    components = ("zxy", "zyx", "zxx", "zyy", "tzx", "tzy")
    frequency_column = "frequency_hz"
    columns_by_component = {
        component: [f"{component}_{suffix}" for suffix in ("r", "i", "var")]
        for component in components
    }
    coherence_components = {"coh_ex": ("zxx", "zxy"), "coh_ey": ("zyx", "zyy")}
    if data.empty:
        columns = [column for names in columns_by_component.values() for column in names]
        return pd.DataFrame(
            columns=[frequency_column, *columns, *coherence_components], dtype=float
        ), []

    # Include every component even if its view has no edit history.
    excluded = {component: [] for component in components}
    for edits in excluded_by_pair.values():
        for row_id, edited_components in edits:
            for component in edited_components:
                excluded[component].append(row_id)

    if not keep_first_duplicate:
        duplicates = find_duplicate_frequencies(data=data, excluded_by_component=excluded)
        if duplicates:
            return None, duplicates

    parts = []
    source_rows = {}
    for component, columns in columns_by_component.items():
        retained = get_retained_component_mask(
            data=data, component=component, excluded_rows=excluded[component]
        )
        # Index by frequency so different components can share a row after alignment.
        # Select both impedance parts and the variance together from the same source row.
        values = data.loc[retained, [frequency_column, *columns]]
        if keep_first_duplicate:
            # Row IDs preserve load order even if the response table has been sorted.
            values = values.sort_index().drop_duplicates(subset=frequency_column, keep="first")
        source_rows[component] = pd.Series(
            data=values.index.to_numpy(), index=values[frequency_column]
        )
        parts.append(values.set_index(keys=frequency_column))

    merged = pd.concat(objs=parts, axis=1).sort_index(ascending=False)
    for channel, (first, second) in coherence_components.items():
        if channel not in data:
            merged[channel] = np.nan
            continue

        # A single coherency value can describe both components only if their source row agrees.
        first_rows = source_rows[first].reindex(index=merged.index)
        second_rows = source_rows[second].reindex(index=merged.index)
        same_source = first_rows.eq(second_rows) | first_rows.isna() | second_rows.isna()
        row_ids = first_rows.where(cond=first_rows.notna(), other=second_rows).where(
            cond=same_source
        )
        merged[channel] = row_ids.map(arg=data[channel])

    merged = merged.reset_index()
    return merged.replace(to_replace=[np.inf, -np.inf], value=np.nan), []


def prepare_export_header(
    header_lines: List[str],
    frequency_count: int,
) -> Tuple[List[str], float]:
    """
    Update the frequency count and determine the output's missing-value marker.

    :param header_lines: Metadata lines from the selected EDI header template.
    :type header_lines: List[str]
    :param frequency_count: Number of frequency rows in the merged response.
    :type frequency_count: int
    :return: Updated header lines and numeric missing-value marker.
    :rtype: Tuple[List[str], float]

    """
    header = [line.rstrip("\r\n") for line in header_lines]
    missing_value = None
    frequency_line = f"  NFREQ={frequency_count}"
    has_frequency_count = False
    for index, line in enumerate(header):
        key, separator, value = line.partition("=")
        if not separator:
            continue
        key = key.strip().upper()
        if key == "NFREQ":
            header[index] = frequency_line
            has_frequency_count = True
        elif key == "EMPTY":
            # Use the same precision for the declared marker and the response blocks.
            marker = format(float(value.strip().strip('"')), ".9E")
            header[index] = f"  EMPTY={marker}"
            missing_value = float(marker)

    if missing_value is None:
        missing_value = 1e32
        head_index = next(
            (index for index, line in enumerate(header) if line.strip().upper() == ">HEAD"), None
        )
        if head_index is None:
            header.insert(0, ">HEAD")
            head_index = 0
        header.insert(head_index + 1, "  EMPTY=1.000000000E+32")

    if not has_frequency_count:
        mt_section = next(
            (index for index, line in enumerate(header)
             if line.strip().upper().startswith(">=MTSECT")),
            None,
        )
        if mt_section is None:
            header.extend([">=MTSECT", frequency_line])
        else:
            header.insert(mt_section + 1, frequency_line)
    return header, missing_value


def write_merged_edi(
    path: Path,
    data: pd.DataFrame,
    header_lines: List[str],
    include_coherency: bool = True,
) -> None:
    """
    Write merged impedance, tipper, and coherency values to an EDI file.

    :param path: Destination EDI file.
    :type path: Path
    :param data: Prepared export table with one row per frequency.
    :type data: pd.DataFrame
    :param header_lines: Metadata lines from the selected EDI header template.
    :type header_lines: List[str]
    :param include_coherency: Whether to include Ex and Ey coherency when available.
    :type include_coherency: bool
    :return: None
    :rtype: NoneType

    """
    if data.empty:
        raise ValueError("There are no retained responses to export.")
    header, missing_value = prepare_export_header(
        header_lines=header_lines, frequency_count=len(data)
    )
    # Use the same response block names as SigMT's EDI reader.
    block_names = {"frequency_hz": "FREQ"}
    for component in ("zxx", "zxy", "zyx", "zyy"):
        block_names.update({
            f"{component}_r": f"{component.upper()}R",
            f"{component}_i": f"{component.upper()}I",
            f"{component}_var": f"{component.upper()}.VAR",
        })
    block_names.update({
        "tzx_r": "TXR.EXP", "tzx_i": "TXI.EXP", "tzx_var": "TXVAR.EXP",
        "tzy_r": "TYR.EXP", "tzy_i": "TYI.EXP", "tzy_var": "TYVAR.EXP",
    })
    if include_coherency:
        # Use the SigMT measurement IDs associated with the selected EDI header.
        remote_reference = sum(line.lstrip().startswith(">HMEAS") for line in header) == 5
        ex_reference, ey_reference = ("107.001", "106.001") if remote_reference else (
            "105.001", "104.001"
        )
        block_names.update({
            "coh_ex": f"COH  MEAS1=101.001 MEAS2={ex_reference}  ROT=NORTH",
            "coh_ey": f"COH  MEAS1=102.001 MEAS2={ey_reference}  ROT=NORTH",
        })

    lines = header
    for column, block in block_names.items():
        if column not in data:
            continue
        values = data[column]
        if not values.notna().any():
            continue
        lines.extend(["", f">{block}  //{len(data)}"])
        values = values.fillna(value=missing_value)
        # Reserve a sign column so positive and negative values line up.
        tokens = [format(value, " .9E") for value in values]
        if column == "frequency_hz" and len(set(tokens)) != len(tokens):
            # Preserve distinct frequencies if they round to the same exported value.
            tokens = [format(value, " .17E") for value in values]
        for start in range(0, len(tokens), 6):
            lines.append(" ".join(tokens[start:start + 6]) + " ")
    lines.extend(["", ">END", ""])

    # Replace the destination only after the entire file has been written successfully.
    temporary_path = None
    try:
        with NamedTemporaryFile(
            mode="w", encoding="utf-8", dir=path.parent, delete=False
        ) as temporary:
            temporary_path = Path(temporary.name)
            temporary.write("\n".join(lines))
        temporary_path.replace(path)
    finally:
        if temporary_path is not None:
            temporary_path.unlink(missing_ok=True)
