"""UI checks against local results; does not rerun or modify scientific outputs."""
import unittest
from pathlib import Path
from unittest.mock import patch
from streamlit.testing.v1 import AppTest
APP = str(Path(__file__).resolve().parents[1] / 'interface/app.py')


class InterfaceTests(unittest.TestCase):
    def test_navigation_filters_and_report(self):
        app = AppTest.from_file(APP).run(timeout=30)
        self.assertFalse(app.exception)
        self.assertEqual([m.value for m in app.metric[:4]], ['8', '16', '299', '0'])
        app.radio(key='page').set_value('Protéines').run()
        self.assertFalse(app.exception)
        app.text_input(key='protein_query').set_value('P07602').run()
        self.assertEqual(len(app.dataframe[0].value), 1)
        self.assertEqual(len(app.dataframe[1].value), 8)
        profiles = app.dataframe[2].value.set_index('Profil')
        self.assertEqual(profiles['Patients'].to_dict(), {'ER+ / PR+ / HER2+': 3, 'ER- / PR- / HER2-': 5})
        self.assertAlmostEqual(profiles.loc['ER+ / PR+ / HER2+', 'Médiane'], 2.251966, places=5)
        self.assertAlmostEqual(profiles.loc['ER- / PR- / HER2-', 'Médiane'], 2.106583, places=5)
        app.toggle(key='significant_only').set_value(True).run()
        self.assertFalse(app.exception)
        self.assertEqual(len(app.dataframe), 0)
        app.radio(key='page').set_value('Rapport').run()
        self.assertFalse(app.exception)
        self.assertTrue(any('Rapport exploratoire' in m.value for m in app.markdown))
        app.radio(key='page').set_value('Méthode & données').run()
        self.assertFalse(app.exception)
        self.assertEqual(len(app.dataframe[0].value), 16)

    def test_failed_run_hides_previous_results(self):
        with patch('interface.data_access.read_state', return_value={'status': 'error', 'error': 'Test contrôlé'}):
            app = AppTest.from_file(APP).run(timeout=30)
        self.assertFalse(app.exception)
        self.assertTrue(app.error)
        self.assertEqual(len(app.metric), 0)


if __name__ == '__main__':
    unittest.main()
