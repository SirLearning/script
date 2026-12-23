import hashlib
import json
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch
import projection_driver as driver
import projection_guard as guard


class DriverTest(unittest.TestCase):
    def test_partition_covers_only_remaining_once(self):
        ids=[f"s{i:04d}" for i in range(2555)]
        blocks=driver.batches(ids)
        self.assertEqual(len(blocks),19)
        self.assertEqual([len(x["ids"]) for x in blocks],[128]*18+[123])
        self.assertEqual([i for b in blocks for i in b["ids"]],ids[128:])
        with self.assertRaises(ValueError): driver.batches(ids[:-1]+[ids[0]])

    def test_partial_and_changed_completed_state(self):
        with tempfile.TemporaryDirectory() as tmp:
            root=Path(tmp)/"batch"
            self.assertEqual(driver.classify(root),"unstarted")
            root.mkdir(); self.assertEqual(driver.classify(root),"partial")
            f=root/"data"; f.write_text("ok")
            (root/"done.json").write_text(json.dumps({"files":{"data":hashlib.sha256(b"ok").hexdigest()}}))
            with self.assertRaises(ValueError): driver.classify(root)
            with patch.object(driver,"REQUIRED",{"data"}),patch.object(driver,"STAGES",()),patch.object(driver,"NESTED_STATUS",()):
                self.assertEqual(driver.classify(root),"complete")
                f.write_text("changed")
                with self.assertRaises(ValueError): driver.classify(root)

    def test_space_stop_wins_even_when_child_exits_zero(self):
        with tempfile.TemporaryDirectory() as tmp:
            root=Path(tmp)
            class FakeProcess: pass
            with patch.object(driver,"check"),patch.object(driver.subprocess,"Popen",return_value=FakeProcess()),patch.object(driver,"wait_monitored",return_value=(0,"space floor tripped")):
                with self.assertRaises(RuntimeError): driver.run_stage(root,"extract","example.py",[],1024)
            status=json.loads((root/"driver_extract.status.json").read_text())
            self.assertEqual(status["exit"],0)
            self.assertEqual(status["space_stop"],"space floor tripped")

    def test_completed_state_rejects_nested_space_stop_with_zero_exit(self):
        with tempfile.TemporaryDirectory() as tmp:
            root=Path(tmp); f=root/"nested.json"; f.write_text(json.dumps({"exit":0,"stopped_by_space_gate":"limit"}))
            digest=hashlib.sha256(f.read_bytes()).hexdigest()
            (root/"done.json").write_text(json.dumps({"files":{"nested.json":digest}}))
            with patch.object(driver,"REQUIRED",{"nested.json"}),patch.object(driver,"STAGES",()),patch.object(driver,"NESTED_STATUS",("nested.json",)):
                with self.assertRaises(ValueError): driver.classify(root)

    def test_free_and_cumulative_space_gates(self):
        with tempfile.TemporaryDirectory() as tmp:
            root=Path(tmp); (root/"payload").write_bytes(b"x"*10)
            disk=type("Disk",(),{"free":2*guard.FREE_FLOOR})()
            with patch.object(guard,"PAINTING",root),patch.object(guard.shutil,"disk_usage",return_value=disk),patch.object(guard,"CAP",100):
                self.assertEqual(guard.check(reserve=80)[0],10)
                with self.assertRaises(OSError): guard.check(reserve=91)
            disk.free=guard.FREE_FLOOR-1
            with patch.object(guard,"PAINTING",root),patch.object(guard.shutil,"disk_usage",return_value=disk):
                with self.assertRaises(OSError): guard.check(reserve=0)


if __name__=="__main__": unittest.main()
