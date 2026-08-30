from pathlib import Path
import json


ROOT = Path(__file__).resolve().parents[1]
CONFIG = json.loads((ROOT / "config.json").read_text(encoding="utf-8"))


def path_from_config(key):
    return ROOT / CONFIG[key]


def ensure_dirs():
    for rel in [
        "data/processed",
        "results/models",
        "results/tables",
        "results/reports",
    ]:
        (ROOT / rel).mkdir(parents=True, exist_ok=True)
