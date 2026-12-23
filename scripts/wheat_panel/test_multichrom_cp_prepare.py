import csv
import gzip
import json
import sys
import tempfile
import unittest
from unittest.mock import patch
from pathlib import Path
from inventory import sha256
import multichrom_cp_prepare
from multichrom_cp_prepare import validate_map


class MapValidationTest(unittest.TestCase):
    def test_source_hash_and_map_gate(self):
        with tempfile.TemporaryDirectory() as tmp:
            root=Path(tmp); anchors=root/"a.tsv"; mp=root/"a.map"
            with anchors.open("w",newline="") as f:
                w=csv.writer(f,delimiter="\t",lineterminator="\n")
                w.writerow(["chromosome","block","bp","relative_cm","marker"])
                for i in range(20): w.writerow(["chr1A",1,100+i*100,i*.2,f"m{i}"])
            mp.write_text("".join(f"chr1A m{i} {i*.2} {100+i*100}\n" for i in range(20)))
            plan={"source_anchor_sha256":{"chr1A":sha256(anchors)},"windows":[{"chromosome":"chr1A","status":"selected","window":{"start_bp":100,"end_bp":2000}}]}
            pos,cm,_=validate_map(plan,"chr1A",anchors,mp)
            self.assertEqual(len(pos),20)
            self.assertAlmostEqual(cm[-1]-cm[0],3.8)
            mp.write_text(mp.read_text().replace("m2 ","bad "))
            with self.assertRaises(ValueError): validate_map(plan,"chr1A",anchors,mp)

    def test_site_loss_chain_and_sample_guard(self):
        with tempfile.TemporaryDirectory() as tmp:
            root=Path(tmp); anchors=root/"a.tsv"; mp=root/"a.map"; sample=root/"samples.tsv"
            with anchors.open("w",newline="") as f:
                w=csv.writer(f,delimiter="\t",lineterminator="\n"); w.writerow(["chromosome","block","bp","relative_cm","marker"])
                for i in range(20): w.writerow(["chr1A",1,100+i*100,i*.2,f"m{i}"])
            mp.write_text("".join(f"chr1A m{i} {i*.2} {100+i*100}\n" for i in range(20)))
            plan=root/"plan.json"; plan.write_text(json.dumps({"source_anchor_sha256":{"chr1A":sha256(anchors)},"windows":[{"chromosome":"chr1A","status":"selected","window":{"start_bp":100,"end_bp":2000}}]}))
            ids=[f"s{i:02d}" for i in range(32)]
            with sample.open("w",newline="") as f:
                w=csv.writer(f,delimiter="\t",lineterminator="\n"); w.writerow(["sample","type","component"])
                w.writerows((iid,"LR" if i<16 else "CL",iid) for i,iid in enumerate(ids))
            vcf=root/"v.vcf.gz"
            with gzip.open(vcf,"wt") as f:
                f.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t"+"\t".join(ids)+"\n")
                for i in range(150):
                    gt=["0/0"]*16+["1/1"]*16
                    if i==0: gt[0]="./."
                    if i==1: gt[0]="0/1"
                    if i==2: gt=["0/0"]*32
                    f.write(f"chr1A\t{100+i*10}\tv{i}\tA\tC\t.\t.\t.\tGT\t"+"\t".join(gt)+"\n")
            out=root/"out"; program=Path(__file__).with_name("multichrom_cp_prepare.py")
            args=[str(program),str(vcf),str(mp),str(anchors),str(plan),sha256(plan),str(sample),"chr1A",str(out)]
            with patch.object(sys,"argv",args), patch.object(multichrom_cp_prepare,"FROZEN_SAMPLES_SHA256",sha256(sample)), patch.object(multichrom_cp_prepare,"FROZEN_IDS",tuple(ids)):
                multichrom_cp_prepare.main()
            report=json.loads(Path(str(out)+".report.json").read_text())
            self.assertEqual(report["counts"],{"raw_records":150,"incomplete":1,"complete_heterozygous":1,"complete_homozygous_monomorphic":1,"retained":147})
            self.assertTrue(report["passed"])


if __name__=="__main__": unittest.main()
