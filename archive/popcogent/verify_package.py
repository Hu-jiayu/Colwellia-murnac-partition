"""Verify archived originals and package hashes. Use --create-manifest only after deliberate edits."""
from pathlib import Path
import argparse, hashlib, json, csv
ROOT=Path(__file__).resolve().parent
def digest(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()
parser=argparse.ArgumentParser()
parser.add_argument('--create-manifest',action='store_true')
args=parser.parse_args()
source=json.loads((ROOT/'transfer_manifest.json').read_text(encoding='utf-8-sig'))
for r in source['files']:
    p=ROOT/r['path']
    assert p.is_file() and p.stat().st_size==r['bytes'] and digest(p)==r['sha256'],r['path']
assert digest(ROOT/'source_export.tar.gz')=='3d0d2f4fb98259d73edc10bab555407a722c4e82b2c896b29cc3f71c123ede8a'
summary=json.loads((ROOT/'analysis/summary.json').read_text(encoding='utf-8'))
assert (summary['genomes'],summary['cold'],summary['temperate'],summary['pairs'],summary['detected_nonself_edges'],summary['detected_cross_genus_edges'])==(113,65,48,6328,57,0)
for name,count in [('01_all_6328_pairs_annotated',6328),('02_detected_nonself_edges',57),('04_genus_pair_summary',10),('05_113_genomes_population_and_metadata',113),('06_population_units',85),('07_genus_summary',4)]:
    tables=[]
    for ext,delim in [('csv',','),('tsv','\t')]:
        with (ROOT/'analysis'/(name+'.'+ext)).open(encoding='utf-8-sig',newline='') as f:
            tables.append(list(csv.DictReader(f,delimiter=delim)))
    assert len(tables[0])==count and tables[0]==tables[1],name
for name in ['结果简析.md','结果简析.txt','结果简析.html','PopCOGenT_结果概览.png','PopCOGenT_结果概览.svg']:
    assert (ROOT/name).is_file() and (ROOT/name).stat().st_size>0,name
manifest=ROOT/'package_manifest.json'
if args.create_manifest:
    files=[{'path':p.relative_to(ROOT).as_posix(),'bytes':p.stat().st_size,'sha256':digest(p)} for p in sorted(ROOT.rglob('*')) if p.is_file() and p!=manifest]
    manifest.write_text(json.dumps({'created_date':'2026-10-19','scope':'All package files except this manifest; original source hashes verified separately.','files':files},ensure_ascii=False,indent=2)+'\n',encoding='utf-8')
package=json.loads(manifest.read_text(encoding='utf-8'))
for r in package['files']:
    p=ROOT/r['path']
    assert p.is_file() and p.stat().st_size==r['bytes'] and digest(p)==r['sha256'],r['path']
actual={p.relative_to(ROOT).as_posix() for p in ROOT.rglob('*') if p.is_file() and p!=manifest}
assert actual=={r['path'] for r in package['files']},'Unexpected or missing files'
print(json.dumps({'status':'PASS','original_files_verified':len(source['files']),'package_files_verified':len(package['files']),'package_bytes_excluding_manifest':sum(r['bytes'] for r in package['files']),'root':str(ROOT)},ensure_ascii=False))
