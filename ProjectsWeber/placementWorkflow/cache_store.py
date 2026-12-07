"""Compressed, transactional evaluation storage; legacy file reads remain supported."""
import hashlib
import json
import os
from pathlib import Path
import sqlite3
import threading
import zlib
import tarfile


class EvaluationStore:
    def __init__(self,run,readonly=False):
        self.run=Path(run); self.path=self.run/'evaluations.sqlite3'
        self.lock=threading.RLock(); self.db=None
        if readonly and not self.path.exists(): return
        self.db=sqlite3.connect(self.path.resolve().as_uri()+'?mode=ro',uri=True,check_same_thread=False) if readonly else sqlite3.connect(self.path,check_same_thread=False)
        self.db.execute('PRAGMA cache_size=-2048')
        self.db.execute('PRAGMA busy_timeout=60000')
        if not readonly:
            self.db.execute('PRAGMA journal_mode=WAL')
            self.db.execute('PRAGMA synchronous=FULL')
            self.db.execute('CREATE TABLE IF NOT EXISTS files(path TEXT PRIMARY KEY,size INTEGER,sha256 TEXT,payload BLOB)')
            self.db.execute('CREATE TABLE IF NOT EXISTS meta(key TEXT PRIMARY KEY,value TEXT)')
            self.db.commit()
            archive=self.run/('evaluations.tar.gz' if (self.run/'evaluations.tar.gz').exists() else 'evaluations.tar')
            if archive.exists() and not self.db.execute("SELECT 1 FROM meta WHERE key='tar_import_complete'").fetchone():
                self.import_archive(archive)

    def __enter__(self): return self
    def __exit__(self,*args): self.close()
    def __del__(self): self.close()

    def close(self):
        db=getattr(self,'db',None)
        if db is not None:
            self.db=None; db.close()

    @staticmethod
    def checked(path):
        parts=Path(path).parts
        if len(parts)!=2 or len(parts[0])!=64 or any(c not in '0123456789abcdef' for c in parts[0]) or parts[1] in ('.','..'):
            raise ValueError('Unsafe evaluation cache path')
        return '/'.join(parts)

    def read_bytes(self,path):
        path=self.checked(path)
        with self.lock:
            row=self.db.execute('SELECT size,sha256,payload FROM files WHERE path=?',(path,)).fetchone() if self.db is not None else None
        if row:
            data=zlib.decompress(row[2])
            if len(data)!=row[0] or hashlib.sha256(data).hexdigest()!=row[1]: raise ValueError('Evaluation cache checksum mismatch')
            return data
        legacy=self.run/'evaluations'/path
        return legacy.read_bytes() if legacy.is_file() else None

    def write_bytes(self,path,data,commit=True):
        path=self.checked(path)
        with self.lock:
            self.db.execute('INSERT OR REPLACE INTO files VALUES (?,?,?,?)',
                            (path,len(data),hashlib.sha256(data).hexdigest(),zlib.compress(data)))
            if commit: self.db.commit()

    def get(self,key,fidelity='full'):
        data=self.read_bytes(key+'/'+fidelity+'.json')
        return json.loads(data) if data is not None else None

    def selection(self,key):
        data=self.read_bytes(key+'/selection.ids')
        return [int(i) for i in data.split()] if data is not None else 'original'

    def put(self,key,layout,data,log=b'',fidelity='full',commit=True):
        with self.lock:
            self.write_bytes(key+'/'+fidelity+'.json',json.dumps(data,allow_nan=False).encode(),False)
            if layout!='original': self.write_bytes(key+'/selection.ids',''.join(f'{i}\n' for i in layout).encode(),False)
            if log: self.write_bytes(key+'/native.log',log,False)
            if commit: self.db.commit()

    def import_archive(self,archive):
        """Stream a verified TAR into compressed SQLite, retaining the TAR backup."""
        count=0
        with tarfile.open(archive,mode='r|*',stream=True) as source:
            for member in source:
                if member.isdir(): continue
                if not member.name.startswith('evaluations/'): raise ValueError('Unexpected TAR member')
                path=self.checked(member.name[len('evaluations/'):])
                if member.islnk():
                    link=member.linkname.removeprefix('evaluations/')
                    data=self.read_bytes(link)
                    if data is None: raise ValueError('Missing TAR hardlink target')
                elif member.isfile():
                    with source.extractfile(member) as content: data=content.read()
                else: raise ValueError('Unsupported TAR entry; backup retained')
                self.write_bytes(path,data,False); count+=1
                if count%1000==0: self.db.commit()
        self.db.commit()
        if self.db.execute('PRAGMA quick_check').fetchone()[0]!='ok': raise ValueError('Imported cache integrity failed')
        self.db.execute("INSERT OR REPLACE INTO meta VALUES('tar_import_complete',?)",(str(count),)); self.db.commit()


if __name__=='__main__':
    import argparse
    parser=argparse.ArgumentParser(description=__doc__); parser.add_argument('--run',required=True)
    args=parser.parse_args()
    with EvaluationStore(args.run) as store:
        print(json.dumps(dict(integrity=store.db.execute('PRAGMA quick_check').fetchone()[0],
                              packed_files=store.db.execute('SELECT COUNT(*) FROM files').fetchone()[0])))
