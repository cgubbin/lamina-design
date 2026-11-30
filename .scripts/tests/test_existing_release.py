import hashlib
import importlib.util
from pathlib import Path
import tempfile
import unittest
import urllib.error

spec = importlib.util.spec_from_file_location('existing_release', Path(__file__).parents[1] / 'check-existing-release.py')
module = importlib.util.module_from_spec(spec)
spec.loader.exec_module(module)


class ExistingReleaseTests(unittest.TestCase):
    def test_existing_different_archive_is_refused(self):
        with tempfile.TemporaryDirectory() as directory:
            archive = Path(directory) / 'candidate.crate'
            archive.write_bytes(b'candidate')
            with self.assertRaises(ValueError):
                module.should_publish(archive, lambda: {'version': {'checksum': hashlib.sha256(b'other').hexdigest()}})

    def test_exact_published_archive_needs_no_duplicate_publish(self):
        with tempfile.TemporaryDirectory() as directory:
            archive = Path(directory) / 'candidate.crate'
            archive.write_bytes(b'candidate')
            self.assertFalse(module.should_publish(archive, lambda: {'version': {'checksum': hashlib.sha256(b'candidate').hexdigest()}}))

    def test_only_not_found_allows_new_publication(self):
        def fail(code):
            def query():
                raise urllib.error.HTTPError('https://crates.io', code, 'test', {}, None)
            return query
        self.assertTrue(module.should_publish(Path('not-needed'), fail(404)))
        for code in (401, 403, 429, 500):
            with self.subTest(code=code), self.assertRaises(urllib.error.HTTPError):
                module.should_publish(Path('not-needed'), fail(code))
