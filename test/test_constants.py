import unittest

import yaml

from sigmt.constants import ProcessingMode


class TestProcessingMode(unittest.TestCase):
    def test_values_match_legacy_strings(self):
        # These strings are stored in existing setup.yaml files.
        self.assertEqual(ProcessingMode.MT_TIPPER, 'MT + Tipper')
        self.assertEqual(ProcessingMode.MT_ONLY, 'MT Only')
        self.assertEqual(ProcessingMode.TIPPER_ONLY, 'Tipper Only')

    def test_lookup_from_stored_string(self):
        self.assertIs(ProcessingMode('MT Only'), ProcessingMode.MT_ONLY)

    def test_legacy_yaml_round_trip(self):
        setup = yaml.safe_load("processing_mode: MT + Tipper\n")
        self.assertEqual(setup['processing_mode'], ProcessingMode.MT_TIPPER)
        dumped = yaml.safe_dump({'processing_mode': ProcessingMode.MT_ONLY.value})
        self.assertEqual(dumped, "processing_mode: MT Only\n")


if __name__ == '__main__':
    unittest.main()
