"""Verify the offline desktop kernel selection, integrity checks and CPU budget."""
from pathlib import Path
import json
import os
import runpy
import tempfile
import unittest
from unittest.mock import patch

ROOT = Path(__file__).resolve().parents[1]
native = runpy.run_path(str(ROOT / 'bridge/desktop_native.py'))
build = runpy.run_path(str(ROOT / 'tools/build_desktop_native.py'))
sample = json.loads((ROOT / 'tests/rust-lih.json').read_bytes())


class DesktopNative(unittest.TestCase):
    def setUp(self):
        env = patch.dict(os.environ, {})
        env.start()
        self.addCleanup(env.stop)
        for key in ('AETHER_RUST','AETHER_RUST_LIBRARY','AETHER_RADIAL_LIBRARY','AETHER_RUST_THREADS'):
            os.environ.pop(key, None)

    def test_select(self):
        triple = native['target']()
        if not triple or not (build['OUT']/triple).is_dir():
            self.skipTest('Build native target first')
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp).resolve()
            folder = root / 'native' / triple
            folder.mkdir(parents=True)
            rust, radial = build['libraries'](triple)
            for name in (rust, radial, 'manifest.json'):
                (folder/name).write_bytes((build['OUT']/triple/name).read_bytes())
            # Windows keeps loaded DLLs locked until process exit. Exercise real
            # ABI checks against the identical permanent build instead of the copy.
            loader = native['ctypes'].CDLL
            def stable(path):
                return loader(str(build['OUT']/triple/Path(path).name))
            with patch.dict(native['selection'].__globals__, {'ROOT':root}), patch.object(native['ctypes'],'CDLL',stable):
                with native['activate'](sample):
                    self.assertEqual(os.environ['AETHER_RUST_LIBRARY'],str(folder/rust))
                    self.assertEqual(os.environ['AETHER_RADIAL_LIBRARY'],str(folder/radial))
                    self.assertEqual(os.environ['AETHER_RUST_THREADS'],'1')
                self.assertNotIn('AETHER_RUST_LIBRARY', os.environ)
                self.assertNotIn('AETHER_RADIAL_LIBRARY', os.environ)
                for skip in [dict(gammaKernel='reference'),dict(bands={'mesh':[2,2,2]}),dict(device='gpu')]:
                    self.assertEqual(native['selection']({**sample,**skip}),{})
                os.environ['AETHER_RUST']='off'
                with native['activate'](sample):
                    self.assertNotIn('AETHER_RUST_LIBRARY',os.environ)
                    self.assertEqual(os.environ['AETHER_RADIAL_LIBRARY'],str(folder/radial))
                os.environ.pop('AETHER_RUST')
                manifest = json.loads((folder/'manifest.json').read_bytes())
                manifest['sha256'][rust]='0'*64
                (folder/'manifest.json').write_text(json.dumps(manifest),encoding='utf-8')
                with self.assertRaisesRegex(ValueError,'digest mismatch'):
                    native['bundled'](root,triple)
                with patch('sys.stderr'):
                    self.assertEqual(native['selection'](sample),{})

    def test_overrides(self):
        os.environ['AETHER_RUST_LIBRARY'] = str(ROOT / 'operator-provided')
        os.environ['AETHER_RUST_THREADS']='64'
        self.assertEqual(native['selection'](sample),{'AETHER_RUST_THREADS':'1'})
        os.environ['AETHER_RUST']='off'
        with native['activate'](sample):
            self.assertNotIn('AETHER_RUST_LIBRARY',os.environ)
        self.assertEqual(os.environ['AETHER_RUST_LIBRARY'],str(ROOT/'operator-provided'))

    def test_package(self):
        for osname, targets in build['TARGETS'].items():
            if not all((build['OUT']/t).is_dir() for t in targets):
                continue
            with self.subTest(os=osname):
                records = build['package'](osname)
                self.assertEqual(len(records),3*len(targets))
                for t in targets:
                    for k in build['libraries'](t):
                        self.assertIn(f'native/{t}/{k}', records)


if __name__ == '__main__':
    unittest.main()
