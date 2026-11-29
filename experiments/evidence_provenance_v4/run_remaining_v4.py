"""Continue frozen evaluation after the checkpointed encoder finishes."""
import os,subprocess,sys,time,json
from pathlib import Path
O=Path(__file__).resolve().parent
while not (O/'encoding_receipt.json').exists():
 log=O/'logs/encoding.log'
 if log.exists() and 'Traceback (most recent call last)' in log.read_text(encoding='utf-8-sig',errors='replace'):
  raise RuntimeError('Encoder failed; full traceback is retained in logs/encoding.log')
 time.sleep(10)
for script,log in [('evaluate_v4.py','evaluation.log'),('verify_report_v4.py','verification.log')]:
 checkpoint=O/'evaluation_checkpoint.json'
 if script=='evaluate_v4.py' and checkpoint.exists() and json.loads(checkpoint.read_text(encoding='utf-8'))['stage']=='COMPLETE':
  print('REUSE completed evaluation checkpoint',flush=True)
  continue
 with (O/'logs'/log).open('wb') as stream:
  subprocess.run([sys.executable,'-u',str(O/script)],cwd=O,env=os.environ,stdout=stream,stderr=subprocess.STDOUT,check=True)
 print('COMPLETED',script,flush=True)
print('V4 supported work and independent verification completed',flush=True)
