#!/usr/bin/env python3
import unittest
from ril_pilot_prepare import select_rows


class PilotPreparationTest(unittest.TestCase):
    def test_duplicate_positions_and_ids_removed_completely(self):
        rows = [('1A', 30, 'u', ('A',)), ('1A', 10, 'x', ('B',)),
                ('1A', 10, 'y', ('A',)), ('1A', 20, 'z', ('B',)),
                ('1A', 40, 'z', ('A',)), ('1A', 5, 'w', ('-',))]
        self.assertEqual([r[2] for r in select_rows(rows)], ['w', 'u'])


if __name__ == '__main__': unittest.main()
