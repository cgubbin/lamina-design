"""Release promotion is tested with inert command stubs; no tag or upload is real."""
import hashlib
import importlib.util
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
import unittest
from unittest.mock import patch

ROOT=Path(__file__).resolve().parents[2]
spec=importlib.util.spec_from_file_location('release_metadata',ROOT/'.scripts/release_metadata.py')
META=importlib.util.module_from_spec(spec);spec.loader.exec_module(META)
GIT_STUB='''import json,os,sys
from pathlib import Path
a=sys.argv[1:]
with open(os.environ['COMMAND_LOG'],'a') as f:f.write(json.dumps(['git',*a])+'\\n')
if a==['rev-parse','--show-toplevel']:print(os.environ['FIXTURE_ROOT'])
elif a[:1]==['status']:print(os.environ.get('DIRTY',''),end='')
elif a==['branch','--show-current']:print(os.environ.get('BRANCH','main'))
elif a[:1]==['fetch']:sys.exit(int(os.environ.get('FETCH_STATUS','0')))
elif a==['rev-parse','HEAD']:print('a'*40)
elif a==['rev-parse','origin/main']:print(os.environ.get('REMOTE_HEAD','a'*40))
elif a[:1]==['show-ref']:sys.exit(0 if os.environ.get('LOCAL_TAG') else 1)
elif a[:1]==['ls-remote']:sys.exit(int(os.environ.get('REMOTE_TAG_STATUS','2')))
elif a[:1]==['tag']:pass
elif a[:1]==['push']:sys.exit(int(os.environ.get('PUSH_STATUS','0')))
else:raise SystemExit('unexpected git command: '+repr(a))
'''


class PromotionTests(unittest.TestCase):
    def setUp(self):
        self.temp=tempfile.TemporaryDirectory(prefix='lamina release test ')
        self.addCleanup(self.temp.cleanup)
        self.root=Path(self.temp.name);self.bin=self.root/'bin';self.bin.mkdir()
        (self.root/'.scripts').mkdir();shutil.copy2(ROOT/'.scripts/release_metadata.py',self.root/'.scripts/release_metadata.py')
        (self.root/'Cargo.toml').write_text('[package]\nname="lamina-mode"\nversion="1.2.3"\n')
        py=self.root/'lamina-py';py.mkdir()
        (py/'Cargo.toml').write_text('[package]\nname="lamina-py"\nversion="1.2.3"\n')
        (py/'pyproject.toml').write_text('[project]\nversion="1.2.3"\n')
        git=self.bin/'git';git.write_text('#!'+sys.executable+'\n'+GIT_STUB);git.chmod(0o755)
        python=self.bin/'python3';python.symlink_to(sys.executable)
        cargo=self.bin/'cargo';cargo.write_text('#!'+sys.executable+'\nraise SystemExit("cargo must not run in tag promotion")\n');cargo.chmod(0o755)
        self.log=self.root/'commands.jsonl'
        self.env=os.environ|{'PATH':str(self.bin)+os.pathsep+os.environ['PATH'],'FIXTURE_ROOT':str(self.root),'COMMAND_LOG':str(self.log)}

    def invoke(self,*args,**extra):
        result=subprocess.run(['bash',str(ROOT/'.scripts/release.sh'),*args],env=self.env|extra,capture_output=True,text=True)
        calls=[json.loads(line) for line in self.log.read_text().splitlines()] if self.log.exists() else []
        return result,calls

    def denied(self,*args,**extra):
        result,calls=self.invoke(*args,**extra);self.assertNotEqual(result.returncode,0,result.stdout)
        self.assertFalse(any(c[1] in ['tag','push'] for c in calls),calls)
        return result

    def test_exact_rust_tag_only(self):
        result,calls=self.invoke('1.2.3');self.assertEqual(result.returncode,0,result.stderr)
        pushes=[c for c in calls if c[1]=='push'];self.assertEqual(pushes,[['git','push','origin','refs/tags/v1.2.3:refs/tags/v1.2.3']])
        self.assertEqual(sum(c[1]=='tag' for c in calls),1)
        self.assertFalse(any(c[1]=='commit' or (c[1]=='push' and '--tags' in c) for c in calls))

    def test_python_uses_separate_tag(self):
        result,calls=self.invoke('1.2.3','python');self.assertEqual(result.returncode,0,result.stderr)
        self.assertEqual([c[-1] for c in calls if c[1]=='push'],['refs/tags/lamina-py-v1.2.3:refs/tags/lamina-py-v1.2.3'])

    def test_dirty_and_nonmain_sources_refused(self):
        self.denied('1.2.3',DIRTY=' M Cargo.toml\n');self.log.unlink()
        self.denied('1.2.3',BRANCH='feature/work')

    def test_stale_main_refused(self):self.denied('1.2.3',REMOTE_HEAD='b'*40)
    def test_manifest_version_mismatch_refused(self):self.denied('1.2.4')
    def test_bump_keyword_is_not_a_version(self):self.denied('patch')
    def test_existing_local_tag_refused(self):self.denied('1.2.3',LOCAL_TAG='yes')
    def test_existing_remote_tag_refused(self):self.denied('1.2.3',REMOTE_TAG_STATUS='0')
    def test_remote_failure_is_not_tag_absence(self):self.denied('1.2.3',REMOTE_TAG_STATUS='128')
    def test_fetch_failure_refused(self):self.denied('1.2.3',FETCH_STATUS='1')
    def test_python_version_mismatch_refused(self):
        (self.root/'lamina-py/pyproject.toml').write_text('[project]\nversion="1.2.4"\n');self.denied('1.2.3','python')
    def test_failed_push_does_not_delete_or_force_tag(self):
        result,calls=self.invoke('1.2.3',PUSH_STATUS='1');self.assertNotEqual(result.returncode,0)
        self.assertFalse(any((c[1]=='tag' and '-d' in c) or (c[1]=='push' and ('--force' in c or '--tags' in c)) for c in calls))


class InputTests(unittest.TestCase):
    def setUp(self):
        self.temp=tempfile.TemporaryDirectory();self.addCleanup(self.temp.cleanup)
        self.root=Path(self.temp.name)/'lamina-core';self.root.mkdir()
        (self.root/'Cargo.toml').write_text('[package]\nname="lamina-core"\nversion="1.2.3"\n[dependencies]\nlamina-units={path="../lamina-units",version="0.1.1"}\n')
        self.data={'schema':1,'package':'lamina-core','siblings':{'lamina-units':{'ref':'a'*40,'version':'0.1.1'}}}
        self.save()
    def save(self):(self.root/'release-dependencies.json').write_text(json.dumps(self.data))
    def test_actual_repository_inputs_are_complete_and_pinned(self):META.inputs(ROOT)
    def test_missing_pin_cannot_fall_back_to_main(self):
        self.data['siblings']={};self.save()
        with self.assertRaises(ValueError):META.inputs(self.root)
    def test_floating_ref_rejected(self):
        self.data['siblings']['lamina-units']['ref']='main';self.save()
        with self.assertRaises(ValueError):META.inputs(self.root)
    def test_checkout_identity_and_version_are_verified(self):
        sibling=self.root.parent/'lamina-units';sibling.mkdir();(sibling/'Cargo.toml').write_text('[package]\nname="lamina-units"\nversion="0.1.1"\n')
        def command(*args,**kw):return '' if 'status' in args else 'a'*40
        with patch.object(META,'command',side_effect=command):self.assertEqual(META.verify(self.root,self.data)['lamina-units']['version'],'0.1.1')
        with patch.object(META,'command',return_value='b'*40):
            with self.assertRaises(ValueError):META.verify(self.root,self.data)
        (sibling/'Cargo.toml').write_text('[package]\nname="lamina-units"\nversion="0.1.2"\n')
        with patch.object(META,'command',side_effect=command):
            with self.assertRaises(ValueError):META.verify(self.root,self.data)
    def test_archive_graph_refuses_path_and_git_overrides(self):
        data={'resolve':{'root':'self'},'packages':[{'id':'self','name':'root','source':None},{'id':'dep','name':'dep','source':'registry+https://github.com/rust-lang/crates.io-index'}]}
        META.registry_graph(data)
        for source in [None,'git+https://example.test/repo']:
            data['packages'][1]['source']=source
            with self.assertRaises(ValueError):META.registry_graph(data)
    def test_provenance_records_artifact_and_lock_hashes(self):
        artifact=self.root/'artifacts';artifact.mkdir();(artifact/'example.crate').write_bytes(b'archive')
        (self.root/'Cargo.lock').write_text('lock')
        output=self.root/'evidence'
        with patch.object(META,'verify',return_value={}),patch.object(META,'command',return_value='a'*40):META.record(self.root,self.data,output,artifact)
        result=json.loads((output/'provenance.json').read_text());self.assertEqual(result['artifact_sha256']['example.crate'],hashlib.sha256(b'archive').hexdigest())
        self.assertEqual(result['lock_sha256']['lamina-core'],hashlib.sha256(b'lock').hexdigest())


if __name__=='__main__':unittest.main()
