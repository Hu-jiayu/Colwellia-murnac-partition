"""Verify the frozen package payload; generated verification/ files are excluded."""
from pathlib import Path
import hashlib
ROOT=Path(__file__).resolve().parents[1]
n=0
for line in (ROOT/'SHA256SUMS').read_text().splitlines():
 digest,name=line.split('  ',1)
 assert hashlib.sha256((ROOT/name).read_bytes()).hexdigest()==digest,name
 n+=1
print(f'PASS: {n} frozen files match SHA256SUMS.')
