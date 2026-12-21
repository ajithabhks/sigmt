import tempfile
import unittest
from pathlib import Path

from sigmt.constants import ChopperStatus
from sigmt.utils.metronix import cal_from_metronix_txt

SAMPLE = """Chopper On
FREQUENCY MAGNITUDE PHASE
0.1 1.0 10.0
1.0 2.0 20.0
Chopper Off
FREQUENCY MAGNITUDE PHASE
0.5 3.0 30.0
"""


class TestReadCalibrationMetronixTxt(unittest.TestCase):
    def test_sections_are_keyed_by_chopper_status(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / 'mfs06e_1.txt'
            path.write_text(SAMPLE)
            data = cal_from_metronix_txt.read_calibration_metronix_txt(filepath=path)

        self.assertEqual(list(data), ['chopper_on', 'chopper_off'])
        self.assertEqual(data[ChopperStatus.ON].shape, (2, 3))
        self.assertEqual(data[ChopperStatus.OFF].shape, (1, 3))
        self.assertEqual(data['chopper_off'][0].tolist(), [0.5, 3.0, 30.0])


if __name__ == '__main__':
    unittest.main()
