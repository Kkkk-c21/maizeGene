"""Independent module execution with explicit failures and read-only input hashes."""
from common import *
import importlib,traceback,time
requested=sys.argv[1:] or ['D1','D2','D3','D4','D5','D6'];engine=Engine('low');status=[]
for name in requested:
 checkpoint=O/'cache'/f'{name}_state.json'
 if checkpoint.exists() and load(checkpoint).get('status','').startswith('COMPLETE'):
  print('REUSE completed',name,flush=True);status.append({'module':name,'status':'REUSED'});continue
 start=time.perf_counter()
 try:
  module=importlib.import_module('D1_D2' if name in ['D1','D2'] else 'D3_D4' if name in ['D3','D4'] else 'D5_D6')
  getattr(module,name)(engine);status.append({'module':name,'status':'COMPLETE','seconds':time.perf_counter()-start})
 except Exception as exc:
  error=traceback.format_exc();(O/f'{name}_error.log').write_text(error,encoding='utf-8');status.append({'module':name,'status':'FAILED','error':repr(exc)});print(error,flush=True)
 for r in INPUTS.values():assert sha(r['path'])==r['sha256']
 save('input_manifest_'+name+'.csv',INPUTS.values());js('cache/module_status_'+name+'.json',status[-1])
print(json.dumps(status,ensure_ascii=False),flush=True)
