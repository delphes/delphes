"""DelphesEventDisplay starts with the detector cards of the repository.

The sample is made with the CMS card: with the other cards, the branches
missing from the file are skipped with a message."""

import re

import pytest

from .conftest import CARDS_DIR, needs_program

pytestmark = needs_program

CARDS = [
    "delphes_card_CMS.tcl",
    "delphes_card_ATLAS.tcl",
    "delphes_card_LHCb.tcl",
    "delphes_card_FCCeh.tcl",
    "delphes_card_IDEA.tcl",
    "delphes_card_ILCgen.tcl",
    "delphes_card_CLICdet_Stage3_fcal.tcl",
    "delphes_card_MuonColliderDet.tcl",
]


@pytest.mark.parametrize("card", CARDS)
def test_display_starts(sample, start_display, card):
    display = start_display(CARDS_DIR / card, sample)
    display.window_url()
    assert display.wait_for(r"\*\* Loaded event 0")
    assert display.process.poll() is None, display.output()[-3000:]
    output = display.output()
    assert "** Detector geometry:" in output
    for problem in ("*** Break", "segmentation violation", "** ERROR"):
        assert problem not in output
    skipped = re.findall(r"\*\* Branch (\S+) not found in the input file, not displayed", output)
    if card == "delphes_card_CMS.tcl":
        assert not skipped
