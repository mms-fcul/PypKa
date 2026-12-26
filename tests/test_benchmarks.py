import subprocess
import sys
from pathlib import Path

import pytest

FIXTURES = Path(__file__).resolve().parent


class TestPKADR:
    benchmark = FIXTURES.parent / "benchmarks" / "pkad-r"

    @pytest.mark.parametrize(
        "script, expected",
        [("benchmark.py", "metrics.csv"), ("shift_metrics.py", "shift_metrics.csv")],
    )
    def test_frozen_scores(self, script, expected):
        output = subprocess.check_output([sys.executable, str(self.benchmark / script)])
        assert output == (self.benchmark / expected).read_bytes()

    def test_shift_boundaries_and_missing_predictions(self, monkeypatch):
        monkeypatch.syspath_prepend(str(self.benchmark))
        from shift_metrics import profile

        rows = [
            {"experiment": "6.54", "null": "6.54", "partial": "7.54"},
            {"experiment": "5.54", "null": "6.54", "partial": ""},
            {"experiment": "8.54", "null": "6.54", "partial": ""},
        ]
        perfect = profile("smoke", "unflagged", rows, "experiment")
        assert perfect["small_n"] == perfect["medium_n"] == perfect["large_n"] == 1
        assert float(perfect["shift_skill_pct"]) == 100
        assert float(perfect["shift_response"]) == 1

        null = profile("smoke", "unflagged", rows, "null")
        assert float(null["shift_skill_pct"]) == float(null["shift_response"]) == 0

        partial = profile("smoke", "unflagged", rows, "partial")
        assert partial["n"] == 1
        assert float(partial["rmse"]) == 1
        assert partial["shift_skill_pct"] == partial["shift_response"] == ""
