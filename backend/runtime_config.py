"""Deployment paths only: external source data are never bundled with the code."""
import os
from pathlib import Path

CODE_ROOT = Path(__file__).resolve().parents[1]
DATA_ROOT = Path(os.getenv('MAIZE_DATA_ROOT', str(CODE_ROOT))).expanduser().resolve()


def data_path(variable, relative):
    return Path(os.getenv(variable, str(DATA_ROOT / relative))).expanduser().resolve()


def runtime_cache():
    return Path(os.getenv('MAIZE_RUNTIME_CACHE', str(CODE_ROOT / 'runtime/cache'))).expanduser().resolve()
