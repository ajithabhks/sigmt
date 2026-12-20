import numpy as np

from sigmt.constants import ChopperStatus


def read_calibration_metronix_txt(filepath):
    """
    Read calibration data "chopper_on" and "chopper_off" from Metronix calibration
    txt file.

    :param filepath: File path
    :type filepath: str or Path

    :return: Dictionary containing chopper_off and chopper_on data as numpy arrays
    :rtype: dict

    """
    calibration_data = {}
    with open(filepath, "r") as f:
        lines = f.readlines()

    rows = {ChopperStatus.ON: [], ChopperStatus.OFF: []}

    current_section = None

    for line in lines:
        line = line.strip()

        # Detect section headers
        if line.startswith("Chopper On"):
            current_section = ChopperStatus.ON
            continue
        elif line.startswith("Chopper Off"):
            current_section = ChopperStatus.OFF
            continue

        # Skip empty or non-data lines
        if not line or line.startswith("FREQUENCY"):
            continue

        # Parse numeric rows
        try:
            parts = line.split()
            if len(parts) == 3:
                freq, mag, phase = map(float, parts)
                if current_section in rows:
                    rows[current_section].append([freq, mag, phase])
        except ValueError:
            continue

    # Convert to numpy arrays

    for status, status_rows in rows.items():
        calibration_data[status] = np.array(status_rows)

    return calibration_data
