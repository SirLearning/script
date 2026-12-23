#!/usr/bin/env python3
"""Isolated fake-process failure tests; no real genotype or EM invocation."""
import json
import pathlib
import tempfile
import unittest
from unittest import mock
import multiregion_lr24_em50_driver as d

class FakeProc:
    calls=0
    scenario=''
    def __init__(self,command,stdout,**kwargs):
        FakeProc.calls+=1;self.returncode=None;self.pid=999999
        a=command[2:];prefix=pathlib.Path(a[a.index('-o')+1]);config=pathlib.Path(a[a.index('-f')+1]);labels=[x.split() for x in config.read_text().splitlines()];donors=[x[0] for x in labels if x[1]=='D'];recipient=next(x[0] for x in labels if x[1]=='R')
        stdout.write('num donor pops = 24\nUsing individuals [1 - 1] as recipients\nN_e value = 10.000000\n');stdout.flush()
        values=['1']*24
        if self.scenario=='nan_matrix':values[0]='nan'
        if self.scenario=='saturated':values=['100']*24
        pathlib.Path(str(prefix)+'.chunkcounts.out').write_text('Recipient '+' '.join(donors)+'\n'+recipient+' '+' '.join(values)+'\n')
        line='0 -1 100 0.01\n';lines=[f'{i} -1 100 0.01\n' for i in range(51)]
        if self.scenario=='nan_em':lines[-1]='50 -1 nan 0.01\n'
        pathlib.Path(str(prefix)+'.EMprobs.out').write_text('EMPAR for '+recipient+'\n'+''.join(lines))
    def wait(self,timeout=None):
        self.returncode=1 if self.scenario=='nonzero' else 0
        return self.returncode

class ExecutionTest(unittest.TestCase):
    def fixture(self,scenario):
        root=pathlib.Path(tempfile.mkdtemp(prefix='synthetic_em50_'));work=root/'jobs';work.mkdir();scope=root/'scope.json';scope.write_text('{}');freeze=root/'freeze.json';donors=[f'd{i}' for i in range(24)];recips=[f'r{i}' for i in range(6)];freeze.write_text(json.dumps({'blind_holdout_ids':['h0']}));cp=root/'fake_cp';cp.write_text('synthetic')
        basis=root/'basis.json';basis.write_text('{}');prep=root/'prep.json';prep.write_text(json.dumps({'sites':1000}));tasks=[]
        for i in range(2):
            conf=work/f'c{i}.donors';conf.write_text(''.join(x+'\tD\n' for x in donors)+recips[i]+'\tR\n');prefix=work/f'job{i}'
            argv=[str(cp),'cp','-j','-f',str(conf),'0','0','-i','50','-in','-iM','-n','10.0','-M','0.01','-s','0','-S','20261219','-g','synthetic.phase','-t','synthetic.ids','-r','synthetic.rec','-o',str(prefix)]
            tasks.append({'window':'chrX','recipient':recips[i],'tag':'low','initial_Ne':10.0,'config_sha256':d.sha256(conf),'argv':argv})
        plan={'CP_sha256':d.sha256(cp),'driver_sha256':d.sha256(pathlib.Path(d.__file__)),'test_sha256':d.sha256(pathlib.Path(d.__file__).with_name('test_multiregion_lr24_em50_driver.py')),'donors':donors,'recipients':recips,'reuse':[],'windows':{'chrX':{'basis':str(basis),'basis_sha256':d.sha256(basis),'prep':str(prep),'prep_sha256':d.sha256(prep)}},'tasks':tasks};manifest=work/'dry_plan.json';manifest.write_text(json.dumps(plan));FakeProc.calls=0;FakeProc.scenario=scenario
        mocks=[mock.patch.object(d,'ROOT',work),mock.patch.object(d,'PLAN',freeze),mock.patch.object(d,'PLAN_HASH',d.sha256(freeze)),mock.patch.object(d,'SCOPE',scope),mock.patch.object(d,'SCOPE_HASH',d.sha256(scope)),mock.patch.object(d,'CP',cp),mock.patch.object(d,'source_inputs',lambda ch:None),mock.patch.object(d.subprocess,'Popen',FakeProc),mock.patch.object(d.os,'killpg',lambda *a:None)]
        def space(reserve):
            if scenario=='zero_exit_space_stop' and reserve==0:raise OSError('synthetic space stop')
        mocks.append(mock.patch.object(d,'space',space))
        return work,tasks,manifest,mocks

    def run_case(self,scenario):
        work,tasks,manifest,mocks=self.fixture(scenario)
        if scenario=='partial':(work/'job0.partial').write_text('partial')
        if scenario=='hash_drift':pathlib.Path(tasks[0]['argv'][tasks[0]['argv'].index('-f')+1]).write_text('changed')
        for m in mocks:m.start()
        try:
            with self.assertRaises((SystemExit,ValueError,FileExistsError)):d.run(d.sha256(manifest))
        finally:
            for m in reversed(mocks):m.stop()
        self.assertFalse(any(work.glob('job1*')),'subsequent task must not run')
        self.assertEqual(FakeProc.calls,0 if scenario in ('partial','hash_drift') else 1)
        if FakeProc.calls:
            result=json.loads((work/'job0.status.json').read_text());self.assertFalse(result['validated'])
            if scenario=='zero_exit_space_stop':self.assertEqual(result['exit'],0);self.assertTrue(result['space_stop'])

    def test_fake_failure_paths(self):
        for name in ('nonzero','zero_exit_space_stop','nan_matrix','saturated','nan_em','partial','hash_drift'):
            with self.subTest(name=name):self.run_case(name)

if __name__=='__main__':unittest.main()
