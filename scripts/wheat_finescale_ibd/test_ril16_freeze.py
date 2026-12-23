#!/usr/bin/env python3
import unittest
from freeze_ril16 import partition


class PartitionTest(unittest.TestCase):
    def test_exact_nonoverlapping_batches(self):
        a=[f'a{i}' for i in range(32)]; b=[f'b{i}' for i in range(32)]; c=[f'c{i}' for i in range(32)]
        groups={'development':a,'tune':b,'final':c,'tune_pairs':[[b[i],b[i+1]] for i in range(0,32,2)]}
        batches=partition(groups)
        self.assertEqual(len(batches),4)
        self.assertEqual([len(x['development']+x['tune']) for x in batches],[16]*4)
        self.assertEqual(sum((x['tune_pairs'] for x in batches),[]),groups['tune_pairs'])
        groups['final']=[a[0]]
        with self.assertRaises(ValueError): partition(groups)


if __name__=='__main__': unittest.main()
