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
        self.assertIs(ProcessingMode(setup['processing_mode']), ProcessingMode.MT_TIPPER)

    def test_str_is_the_stored_text(self):
        self.assertEqual(str(ProcessingMode.MT_ONLY), 'MT Only')
        self.assertEqual(f'{ProcessingMode.MT_ONLY}', 'MT Only')


class TestInstrument(unittest.TestCase):
    def test_matches_stored_interface(self):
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

    def test_spelling_helpers(self):
        self.assertEqual(Instrument.METRONIX.lower(), 'metronix')
        self.assertEqual(Instrument.METRONIX.upper(), 'METRONIX')
        self.assertEqual(Instrument.METRONIX.title(), 'Metronix')

    def test_str_and_fstring_use_stored_spelling(self):
        self.assertEqual(str(Instrument.PHOENIX), 'Phoenix')
        self.assertEqual(f'{Instrument.METRONIX}', 'Metronix')

    def test_title_gives_plain_str_for_yaml(self):
        # A bare member would be dumped as a Python object tag.
        self.assertIs(type(Instrument.PHOENIX.title()), str)
        self.assertEqual(yaml.safe_dump({'interface': Instrument.PHOENIX.title()}),
                         "interface: Phoenix\n")


if __name__ == '__main__':
    unittest.main()
