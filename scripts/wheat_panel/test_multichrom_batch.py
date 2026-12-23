import json
import sys
import tempfile
import unittest
from pathlib import Path
from multichrom_batch import run_checked


class BatchTest(unittest.TestCase):
    def test_records_real_status_and_refuses_reuse(self):
        with tempfile.TemporaryDirectory() as tmp:
            log=Path(tmp)/"job.log"; status=Path(tmp)/"job.json"
            self.assertEqual(run_checked([sys.executable,"-c","raise SystemExit(7)"],log,status),7)
            self.assertEqual(json.loads(status.read_text())["exit"],7)
            with self.assertRaises(FileExistsError):
                run_checked([sys.executable,"-c","pass"],log,status)


if __name__=="__main__": unittest.main()
