"""Version selection only. This module never changes SD scoring or admission."""
import hashlib,json,os
from pathlib import Path

from .runtime_config import DATA_ROOT as PROJECT
RELEASE_POINTER=Path(__file__).with_name('function_prediction_data_release.json')

def active_function_data(legacy,model_version):
    override=os.getenv('MAIZE_FUNCTION_DATA','').strip()
    if override:return Path(override).resolve()
    if not RELEASE_POINTER.exists():return Path(legacy)
    pointer=json.loads(RELEASE_POINTER.read_text(encoding='utf-8'))
    if pointer.get('schema_version')!=1:raise ValueError('Unsupported function data release schema')
    directory=(PROJECT/pointer['data_directory']).resolve()
    if not directory.is_relative_to(PROJECT/'experiments'):
        raise ValueError('Function data release must stay within project experiments')
    path=directory/'catalog_manifest.json'
    data=path.read_bytes();manifest=json.loads(data)
    if hashlib.sha256(data).hexdigest()!=pointer['catalog_manifest_sha256']:
        raise ValueError('Active function data manifest hash mismatch')
    if manifest['data_version']!=pointer['expected_data_version'] or manifest['model_version']!=model_version:
        raise ValueError('Active function data version/model mismatch')
    return directory
