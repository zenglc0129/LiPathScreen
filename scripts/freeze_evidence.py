"""Append-only evidence pins for tier A derivatives. Never invokes custody or test inference."""
from pathlib import Path
import hashlib,sys,json
def sha(f):
    with Path(f).open('rb') as inp:return hashlib.file_digest(inp,'sha256').hexdigest()
def verify(path):
    data=json.loads(path.read_bytes())
    for name,h in data.items():
        p=Path(name)
        if not p.exists() and p.parent==Path('data'):p=Path('work/staging')/p.name
        if sha(p)!=h:raise ValueError(name)
    print('Matched SHA-256 digests',len(data),path)
if __name__=='__main__':
    f=Path('evidence/analysis_pins.json')
    if '--seal' in sys.argv:
        files={str(p.as_posix()):sha(p) for p in sorted(Path('evidence').glob('*')) if p.is_file() and p!=f}
        files['data/test_362_anonymized_paired_scalars.csv']=sha('work/staging/test_362_anonymized_paired_scalars.csv')
        with f.open('x',encoding='utf8') as out:json.dump(files,out,indent=2)
    verify(f)
