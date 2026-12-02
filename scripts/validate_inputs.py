from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
SRC = ROOT / "src"
if str(SRC) not in sys.path:
    sys.path.insert(0, str(SRC))

from nf_top100.config import DEFAULT_DATA_DIR
from nf_top100.io import validate_inputs

if __name__ == "__main__":
    result = validate_inputs(DEFAULT_DATA_DIR)
    result.write_json(ROOT / "reports" / "input_validation.json")
    failed = result.failed
    print(f"checks={len(result.checks)}, failed={len(failed)}")
    raise SystemExit(1 if failed else 0)
