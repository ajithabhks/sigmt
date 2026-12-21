import unittest

import yaml

from sigmt.constants import CalibrationSource, ChopperStatus, Instrument, ProcessingMode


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


class TestChopperStatus(unittest.TestCase):
    def test_values_match_calibration_dict_keys(self):
        self.assertEqual(ChopperStatus.ON, 'chopper_on')
        self.assertEqual(ChopperStatus.OFF, 'chopper_off')

    def test_members_index_dicts_keyed_by_plain_strings(self):
        data = {'chopper_on': 1, 'chopper_off': 0}
        self.assertEqual(data[ChopperStatus.ON], 1)
        self.assertEqual(data[ChopperStatus.OFF], 0)

    def test_from_flag(self):
        self.assertIs(ChopperStatus.from_flag(1), ChopperStatus.ON)
        self.assertIs(ChopperStatus.from_flag(0), ChopperStatus.OFF)
        self.assertIs(ChopperStatus.from_flag(2), ChopperStatus.UNKNOWN)
        self.assertIs(ChopperStatus.from_flag(None), ChopperStatus.UNKNOWN)

    def test_from_flag_accepts_numpy_ints(self):
        import numpy as np
        self.assertIs(ChopperStatus.from_flag(np.uint8(1)), ChopperStatus.ON)
        self.assertIs(ChopperStatus.from_flag(np.int32(0)), ChopperStatus.OFF)


class TestCalibrationSource(unittest.TestCase):
    def test_values_match_stored_setup_yaml(self):
        self.assertEqual(CalibrationSource.XML, 'xml')
        self.assertEqual(CalibrationSource.METRONIX_TXT, 'metronix_txt')
        self.assertEqual(CalibrationSource.PHOENIX_JSON, 'phoenix_json')

    def test_compares_equal_to_combo_box_text(self):
        stored = yaml.safe_load("preferred_cal_file: metronix_txt\n")['preferred_cal_file']
        self.assertEqual(stored, CalibrationSource.METRONIX_TXT)


if __name__ == '__main__':
    unittest.main()
