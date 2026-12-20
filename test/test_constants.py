import unittest

import yaml

from sigmt.constants import Instrument, ProcessingMode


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


class TestInstrument(unittest.TestCase):
    def test_value_matches_stored_interface(self):
        # setup.yaml stores the capitalised spelling under "interface".
        self.assertEqual(Instrument.METRONIX, 'Metronix')
        self.assertEqual(Instrument.PHOENIX, 'Phoenix')

    def test_lookup_ignores_case(self):
        self.assertIs(Instrument('metronix'), Instrument.METRONIX)
        self.assertIs(Instrument('PHOENIX'), Instrument.PHOENIX)
        self.assertIs(Instrument('Metronix'), Instrument.METRONIX)

    def test_unknown_instrument_raises(self):
        with self.assertRaises(ValueError):
            Instrument('adu')

    def test_value_is_plain_string_for_yaml(self):
        dumped = yaml.safe_dump({'interface': Instrument.PHOENIX.value})
        self.assertEqual(dumped, "interface: Phoenix\n")

    def test_str_and_fstring_use_the_value(self):
        self.assertEqual(str(Instrument.PHOENIX), 'Phoenix')
        self.assertEqual(f'{Instrument.METRONIX}', 'Metronix')
