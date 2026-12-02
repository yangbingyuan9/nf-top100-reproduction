from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
SRC = ROOT / "src"
if str(SRC) not in sys.path:
    sys.path.insert(0, str(SRC))

from nf_top100.config import CORE_ORDER, EXPECTED_ALL8_COMMON_COUNTS
from nf_top100.accounting import assign_tl_group


def test_tl_groups():
    assert assign_tl_group(2.5) == "G1"
    assert assign_tl_group(2.500001) == "G2"
    assert assign_tl_group(3.0) == "G2"
    assert assign_tl_group(3.000001) == "G3"
    assert assign_tl_group(3.5) == "G3"
    assert assign_tl_group(4.0) == "G4"
    assert assign_tl_group(4.000001) == "G5"


def test_configuration_integrity():
    assert len(CORE_ORDER) == 8
    assert sum(EXPECTED_ALL8_COMMON_COUNTS.values()) == 97
