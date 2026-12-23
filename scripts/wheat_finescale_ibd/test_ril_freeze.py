#!/usr/bin/env python3
import unittest
from ril_freeze import assign, block_role


class FreezeTest(unittest.TestCase):
    def test_partition_and_pairs(self):
        ids = [f'R{i:03}' for i in range(406)]
        a = assign(ids)
        self.assertEqual(a, assign(list(reversed(ids))))
        self.assertEqual([len(a[k]) for k in ('development', 'tune', 'final')], [32, 32, 32])
        self.assertEqual(len(set(sum((a[k] for k in ('development', 'tune', 'final')), []))), 96)
        self.assertEqual(len(a['tune_pairs']), 16)
        self.assertEqual(set(sum((list(p) for p in a['tune_pairs']), [])), set(a['tune']))

    def test_reject_invalid_and_block_boundaries(self):
        with self.assertRaises(ValueError):
            assign(['x'] * 406)
        self.assertEqual(block_role(1, 2_000_000), 'input')
        self.assertEqual(block_role(2_000_000, 2_000_000), 'input')
        self.assertEqual(block_role(2_000_001, 2_000_000), 'withheld')
        with self.assertRaises(ValueError):
            block_role(0, 2_000_000)


if __name__ == '__main__':
    unittest.main()
