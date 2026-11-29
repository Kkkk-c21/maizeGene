from pathlib import Path
import hashlib,json,ast,difflib,shutil,subprocess,sys,csv,platform,importlib.metadata
W=Path(__file__).resolve().parent/'flowering_audit_20261123'
S=Path(__file__).resolve().parent/'github_audit/4b8a0c13ca4c8ef1e59aa44883781b995d1fdbfb'
ROOT=Path(r'D:\cyq\maizeGene')
for d in ['original_code','compatibility_code','diffs','inputs','logs']:(W/d).mkdir(exist_ok=True)
files={'Training_results_for_different_features.py':'1e120ed0b12baefcb4a30d432727476e947b6cfd','predresult.py':'8d63859a0f6d4cea89e43ecdc9f69d1651ed2adb'}
receipt=[];issues=[];patches=[]
for name,expected in files.items():
    src=S/'Section5/code'/name;raw=src.read_bytes();gitsha=hashlib.sha1(f'blob {len(raw)}\0'.encode()+raw).hexdigest();assert gitsha==expected
    dst=W/'original_code'/name
    if not dst.exists():dst.write_bytes(raw)
    assert dst.read_bytes()==raw
    original=raw.decode('utf-8');modified=original
    changes=[('np.float','float','NumPy removed scalar alias; equivalent Python float'),('np.int','int','NumPy removed scalar alias; equivalent Python int')]
    if name=='predresult.py':changes += [("pd.read_excel('train.xlsx')","pd.read_excel('inputs/train.xlsx')",'Path-only input resolution; byte-identical original workbook'),("pd.read_excel('test.xlsx')","pd.read_excel('inputs/test.xls')",'Actual original extension .xls preserved; no format conversion')]
    else:changes += [("pd.read_excel('input.xlsx')","pd.read_excel('inputs/train.xlsx')",'Path-only planned alias to the public workbook matching all 126 expected columns; never changes sample contents')]
    for old,new,reason in changes:
        count=modified.count(old)
        if count:modified=modified.replace(old,new);patches.append({'file':name,'old':old,'new':new,'occurrences':count,'reason':reason,'scope':'compatibility_only_not_training_executed'})
    ast.parse(modified)
    (W/'compatibility_code'/name).write_text(modified,encoding='utf-8',newline='')
    (W/'diffs'/(name+'.diff')).write_text(''.join(difflib.unified_diff(original.splitlines(keepends=True),modified.splitlines(keepends=True),fromfile='original_code/'+name,tofile='compatibility_code/'+name)),encoding='utf-8',newline='')
    tree=ast.parse(original)
    assigned={n.attr for n in ast.walk(tree) if isinstance(n,ast.Attribute) and isinstance(n.ctx,ast.Store) and isinstance(n.value,ast.Name) and n.value.id=='self'}
    for n in ast.walk(tree):
        if isinstance(n,ast.Attribute) and isinstance(n.ctx,ast.Load) and isinstance(n.value,ast.Name) and n.value.id=='self' and n.attr not in assigned and n.attr!='train':issues.append({'file':name,'line':n.lineno,'missing_self_member':n.attr,'classification':'algorithm_definition_missing_not_fixed'})
    receipt.append({'file':name,'commit':'4b8a0c13ca4c8ef1e59aa44883781b995d1fdbfb','git_blob_sha1':gitsha,'sha256':hashlib.sha256(raw).hexdigest(),'url':'https://github.com/hanlinqian/IntegrativeNetworkMap/blob/4b8a0c13ca4c8ef1e59aa44883781b995d1fdbfb/Section5/code/'+name})
for name in ['train.xlsx','test.xls']:
    src=ROOT/'reference/INM_Section5'/name;dst=W/'inputs'/name
    if not dst.exists():shutil.copyfile(src,dst)
    assert hashlib.sha256(src.read_bytes()).digest()==hashlib.sha256(dst.read_bytes()).digest()
src=S/'Section5/data/traingene-34pos+34neg.txt';dst=W/'inputs/traingene-34pos+34neg.txt'
if not dst.exists():shutil.copyfile(src,dst)
envcode="import sys,platform,importlib.metadata as m,json;pkgs=['numpy','pandas','scikit-learn','tensorflow','keras','xgboost','imbalanced-learn','openpyxl','xlrd','plotnine','tqdm'];d={x.metadata['Name'].lower():x.version for x in m.distributions()};print(json.dumps({'python':sys.version,'executable':sys.executable,'platform':platform.platform(),'dependencies':{p:d.get(p.lower()) for p in pkgs}},indent=2))"
py=ROOT/'.venv/Scripts/python.exe'
env=subprocess.run([str(py),'-B','-c',envcode],capture_output=True,text=True,encoding='utf-8',cwd=W,timeout=120)
(W/'environment.json').write_text(env.stdout,encoding='utf-8')
runs=[]
for name in files:
    # Execute original files once in an isolated directory. The current environment's missing TensorFlow
    # stops imports before any training or checkpoint write. Never retry or suppress failed model branches.
    cmd=[str(py),'-B',str(W/'original_code'/name)]
    run=subprocess.run(cmd,capture_output=True,text=True,encoding='utf-8',errors='replace',cwd=W,timeout=60)
    (W/'logs'/(name+'.stdout.log')).write_text(run.stdout,encoding='utf-8')
    (W/'logs'/(name+'.stderr.log')).write_text(run.stderr,encoding='utf-8')
    assert run.returncode!=0 and 'tensorflow' in run.stderr and 'ModuleNotFoundError' in run.stderr
    runs.append({'command':cmd,'cwd':str(W),'exit_code':run.returncode,'status':'failed_at_import_before_training','stderr_log':'logs/'+name+'.stderr.log','trained':False})
(W/'source_code_receipt.json').write_text(json.dumps(receipt,indent=2),encoding='utf-8')
(W/'compatibility_patch_manifest.json').write_text(json.dumps(patches,indent=2),encoding='utf-8')
(W/'preflight_result.json').write_text(json.dumps({'original_script_attempts':runs,'static_undefined_members':issues,'algorithm_changes_made':False,'compatibility_copies_trained':False,'original_prediction_success':False,'stop_reason':'Even after environment and path compatibility, KNN/AdaBoost objects and parameter grids are not defined. Selecting or dropping them changes algorithm; user requested stop at this boundary.'},ensure_ascii=False,indent=2),encoding='utf-8')
print(json.dumps({'original_script_attempts':runs,'static_undefined_members':issues,'training_performed':False},ensure_ascii=True,indent=2),flush=True)
