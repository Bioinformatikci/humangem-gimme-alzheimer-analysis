import subprocess
import sys
from pathlib import Path


ROOT = Path(__file__).resolve().parent
SCRIPTS = [
    "01_prepare_expression.py",
    "02_run_gimme.py",
    "03_qc_compare.py",
    "04_subsystem_summary.py",
    "05_make_figures.py",
]


for script in SCRIPTS:
    print(f"\n=== running {script} ===", flush=True)
    subprocess.run([sys.executable, str(ROOT / "scripts" / script)], check=True)

print("\nPipeline finished.")
