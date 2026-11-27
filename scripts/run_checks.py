"""Run the four portable checks; no downloads or external scientific tools."""
from pathlib import Path
import subprocess,sys,json,platform,datetime
ROOT=Path(__file__).resolve().parents[1]
OUT=ROOT/'verification';OUT.mkdir(exist_ok=True)
checks=['verify_tables.py','reproduce_trait_check.py','reproduce_association_check.py','verify_ani_concordance.py']
results=[]
for name in checks:
 p=subprocess.run([sys.executable,str(ROOT/'scripts'/name)],cwd=ROOT,text=True,capture_output=True)
 (OUT/(Path(name).stem+'.log')).write_text(p.stdout+p.stderr)
 results.append({'script':name,'exit_code':p.returncode})
 print(('PASS' if p.returncode==0 else 'FAIL')+' '+name,flush=True)
import numpy as np
report={'executed_at':datetime.datetime.now().astimezone().isoformat(),'python':platform.python_version(),'numpy':np.__version__,'checks':results,'status':'PASS' if all(r['exit_code']==0 for r in results) else 'FAIL','scope':'Portable data and statistical checks only; not an end-to-end scientific workflow rerun.'}
(OUT/'run_summary.json').write_text(json.dumps(report,indent=2)+'\n')
sys.exit(0 if report['status']=='PASS' else 1)
