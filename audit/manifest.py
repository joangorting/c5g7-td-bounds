"""Canonical SHA-256 inventory, including an explicit byte ceiling."""
import sys,hashlib
from pathlib import Path
base=Path(__file__).resolve().parents[1]
file=base/'MANIFEST.sha256'
lines=[]
size=0
for p in sorted(base.rglob('*')):
    if p.is_symlink():raise ValueError(p)
    if p==file or p.is_dir():continue
    if not p.is_file():raise ValueError(p)
    data=p.read_bytes()
    size+=len(data)
    lines.append(hashlib.sha256(data).hexdigest()+'  '+p.relative_to(base).as_posix()+'\n')
body=''.join(lines).encode()
if size+len(body)>=50_000_000:raise ValueError('package size')
if sys.argv[1:]==['--generate']:file.write_bytes(body)
if file.read_bytes()!=body:raise ValueError('inventory or digest mismatch')
print('Manifest PASS',len(lines),'files',size+len(body),'bytes',hashlib.sha256(body).hexdigest())
