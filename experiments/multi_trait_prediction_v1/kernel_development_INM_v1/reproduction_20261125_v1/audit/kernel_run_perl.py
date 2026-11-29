from pathlib import Path
import subprocess,json,time,hashlib,sys,ctypes
ROOT=Path(r'D:\cyq\maizeGene\experiments\multi_trait_prediction_v1\kernel_development_INM_v1')
RUN=ROOT/'reproduction_20261125_v1';PERL=Path(r'C:\Program Files\Git\usr\bin\perl.exe')
def posix(p):return str(p).replace('\\','/')
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
source_hashes={str(p):sha(p) for p in (ROOT/'original_section4').rglob('*') if p.is_file()}
if not (RUN/'audit/kernel_run_perl.py').exists():(RUN/'audit/kernel_run_perl.py').write_bytes(Path(__file__).read_bytes())
statuspath=RUN/'audit/perl_execution_receipt.json'
receipt=json.loads(statuspath.read_text(encoding='utf-8')) if statuspath.exists() else {'tasks':{},'rng_seed':20261125,'iterations':1000,'interpreter':str(PERL),'state':'running'}
class Memory(ctypes.Structure):
    _fields_=[('length',ctypes.c_ulong),('load',ctypes.c_ulong)]+[(x,ctypes.c_ulonglong) for x in ['total','available','page','availpage','virtual','availvirtual','extended']]
memory=Memory();memory.length=ctypes.sizeof(memory);ctypes.windll.kernel32.GlobalMemoryStatusEx(ctypes.byref(memory))
receipt['available_RAM_before_Perl_bytes']=memory.available
if memory.available<2*1024**3:raise RuntimeError('Less than2GiB available; pause instead of loading Perl edge hash')
def run(name,args,timeout=180):
    if name in receipt['tasks']:
        if receipt['tasks'][name]['exit_code']==0:print('reuse completed '+name,flush=True);return
        raise RuntimeError('Previous failed task preserved; inspect before retry '+name)
    stdout=RUN/'logs'/(name+'.stdout.log');stderr=RUN/'logs'/(name+'.stderr.log')
    if stdout.exists() or stderr.exists():raise RuntimeError('Log collision, inspect before continuing: '+name)
    cmd=[str(PERL),*map(str,args)];start=time.time();print('start '+name,flush=True)
    try:
        with stdout.open('xb') as out,stderr.open('xb') as err:
            proc=subprocess.run(cmd,cwd=ROOT/'inputs',stdout=out,stderr=err,timeout=timeout)
        entry={'command':cmd,'cwd':str(ROOT/'inputs'),'exit_code':proc.returncode,'seconds':time.time()-start,'stdout':str(stdout),'stderr':str(stderr)}
    except Exception as e:
        entry={'command':cmd,'exit_code':-1,'seconds':time.time()-start,'error':repr(e)}
    receipt['tasks'][name]=entry
    if entry['exit_code']!=0:receipt['state']='paused_at_execution_error'
    statuspath.write_text(json.dumps(receipt,indent=2),encoding='utf-8')
    if entry['exit_code']!=0:raise RuntimeError('Task failed; preserved and paused: '+name)
    print('complete '+name+f' {entry["seconds"]:.2f}s',flush=True)

run('perl_version',['-e','print "Perl=$^V OS=$^O\\n"; use List::Util; print "ListUtil=$List::Util::VERSION\\n";'])
for name in ['net-direct.corrected.pl','net-pavlue.corrected.pl','45+17test.corrected.pl']:
    run('syntax_'+name,['-c',posix(RUN/'corrected_code'/name)])
seed=posix(ROOT/'inputs/62kernel.txt');network=posix(ROOT/'inputs/edge-slimio-lowconf.txt')
run('original_net_direct',[posix(ROOT/'original_section4/code/net-direct.pl'),seed,posix(RUN/'original_results/kernel_neighborhood_induced_edges.tsv')])
run('original_net_pvalue',[posix(ROOT/'original_section4/code/net-pavlue.pl'),'62','1000',seed])
run('original_holdout_single_uncontrolled',[posix(ROOT/'original_section4/code/45+17test.pl'),seed])
run('corrected_net_pvalue',[posix(RUN/'corrected_code/net-pavlue.corrected.pl'),'62','1000',seed,'20261125',network,posix(RUN/'corrected_results/permutation_null.tsv')])
run('corrected_holdout_1000',[posix(RUN/'corrected_code/45+17test.corrected.pl'),seed,network,'1000','20261125',posix(RUN/'corrected_results/holdout_45_17.tsv'),posix(RUN/'inputs/background_nodes.txt')])
assert all(sha(Path(p))==h for p,h in source_hashes.items())
receipt.update(state='completed',original_code_hashes_unchanged=True,extraction_reused_for_corrected_analysis='Original net-direct output reused; corrected copy changes I/O validation/path only, not extraction logic. No duplicate full extraction built.',original_holdout_repetition_note='One native original run only;1000 corrected repetitions with cached network avoid1000 full file reloads. Original hash-iteration split is uncontrolled.')
statuspath.write_text(json.dumps(receipt,indent=2),encoding='utf-8')
print(json.dumps({'state':receipt['state'],'tasks_completed':len(receipt['tasks'])}),flush=True)
