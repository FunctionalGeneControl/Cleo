"""ArchR refusing doublet scoring (W223): prep_combine_doublet_calls must work with NA
scores (new tables) and with -1 scores (tables written before the archr_doublets_scored column existed, e.g. older
monocyte runs), and use SOLO only. The ArchR side is tested with tests/atac/e2e/refusal_mock.sh."""
import os
import sys

import numpy as np
import pandas as pd
import pytest

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "..", "workflow", "scripts", "01_preprocessing"))
sys.path.insert(0, os.path.join(HERE, "..", "..", "workflow", "scripts", "common"))
import combine_doublet_calls as cdc  # noqa: E402


def tables(score, column):
    valid = ["A-1", "B-1", "C-1", "D-1"]
    solo = pd.DataFrame({"barcode": valid, "solo_prob_doublet": [.9, .1, .2, .1], "solo_prob_singlet": [.1, .9, .8, .9],
                         "solo_call": ["doublet", "singlet", "singlet", "singlet"]})
    atac = pd.DataFrame({"barcode": valid, "in_fragments": True, "atac_qc_pass": [True, True, True, False],
                         "archr_doublet": False, "DoubletScore": score, "DoubletEnrichment": score})
    if column is not None:
        atac["archr_doublets_scored"] = column
    return valid, solo, atac


@pytest.mark.parametrize("score,column", [(np.nan, False), (-1.0, None)])
def test_refused_sample_is_solo_only(score, column):
    valid, solo, atac = tables(score, column)
    assert cdc.archr_scored_status(atac) is False
    out = cdc.combine(valid, solo, atac, "all", "S1")
    assert out["keep_atac"].tolist() == [False, True, True, False]   # ATAC QC pass and not a SOLO doublet
    assert not out["archr_doublet"].any()


def test_scored_sample_and_bad_column(capsys):
    valid, solo, atac = tables(0.5, True)
    assert cdc.archr_scored_status(atac) is True
    valid, solo, atac = tables(0.5, None)
    assert cdc.archr_scored_status(atac) is True
    atac["archr_doublets_scored"] = [True, False, True, True]
    with pytest.raises(SystemExit):
        cdc.archr_scored_status(atac)
    assert "CLEO-E221" in capsys.readouterr().err
