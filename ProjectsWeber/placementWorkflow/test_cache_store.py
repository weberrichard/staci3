"""Synthetic storage/checkpoint regression checks; no real network data."""
import io
import json
from pathlib import Path
import tarfile
import tempfile
import unittest
import zlib
from cache_store import EvaluationStore
from nsga2 import Archive


class CacheStoreTests(unittest.TestCase):
    def test_many_evaluations_do_not_create_per_layout_files(self):
        with tempfile.TemporaryDirectory() as name:
            root=Path(name)
            with EvaluationStore(root) as cache:
                for i in range(1000):
                    key=f'{i:064x}'; cache.put(key,[0],dict(status='ok',gamma=i/1000))
                self.assertEqual(cache.get(f'{123:064x}')['gamma'],.123)
                self.assertEqual(cache.selection(f'{123:064x}'),[0])
                self.assertLessEqual(len(list(root.iterdir())),3)
                self.assertFalse((root/'evaluations').exists())

    def test_verified_tar_is_imported_without_extracting_or_removing_backup(self):
        with tempfile.TemporaryDirectory() as name:
            root=Path(name); key='a'*64
            backup=root/'evaluations.tar.gz'
            with tarfile.open(backup,'w:gz') as archive:
                for suffix,data in [('full.json',b'{"status":"ok","gamma":0.2}'),('selection.ids',b'0\n1\n')]:
                    member=tarfile.TarInfo('evaluations/'+key+'/'+suffix); member.size=len(data)
                    archive.addfile(member,io.BytesIO(data))
            with EvaluationStore(root) as cache:
                self.assertEqual(cache.get(key)['gamma'],.2)
                self.assertEqual(cache.selection(key),[0,1])
            self.assertTrue(backup.exists()); self.assertFalse((root/'evaluations').exists())
            with EvaluationStore(root,readonly=True) as cache: self.assertEqual(cache.get(key)['gamma'],.2)

    def test_corruption_and_path_escape_are_rejected(self):
        with tempfile.TemporaryDirectory() as name,EvaluationStore(name) as cache:
            key='b'*64; cache.put(key,[],dict(status='ok',gamma=1.))
            with self.assertRaises(ValueError): cache.read_bytes('../full.json')
            cache.db.execute('UPDATE files SET payload=? WHERE path=?',(b'bad',key+'/full.json'));cache.db.commit()
            with self.assertRaises((ValueError,zlib.error)): cache.get(key)

    def test_population_checkpoint_and_archive_are_one_transaction(self):
        with tempfile.TemporaryDirectory() as name:
            archive=Archive(Path(name)/'archive.sqlite3')
            try:
                archive.add([],1.,0.); archive.checkpoint(dict(generation=1,rng={'state':123},positions=[[]]))
                archive.finish_generation()
                archive.add([0],.2,100.);archive.checkpoint(dict(generation=2))
                archive.db.rollback()
                self.assertEqual(archive.saved_state()['generation'],1)
                self.assertEqual(archive.db.execute('SELECT COUNT(*) FROM layouts').fetchone()[0],1)
            finally: archive.close()


if __name__=='__main__': unittest.main()
