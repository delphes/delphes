"""Command line of the DelphesEventDisplay program."""

import signal
import subprocess

import pytest

from .conftest import CMS_CARD, EVENT_DISPLAY, REPO_ROOT, needs_program

pytestmark = needs_program

OPTIONS = ["--help", "--web=", "--event=", "--summary", "--tk-volume-from=", "--tk-coverage-from=",
           "--muon-acceptance-from=", "--calo-binning-from="]


def run(*args, timeout=60):
    """Runs the program until it ends (only for arguments that stop it before the display starts)."""
    return subprocess.run([str(EVENT_DISPLAY)] + [str(a) for a in args], cwd=REPO_ROOT,
                          capture_output=True, text=True, timeout=timeout)


@pytest.mark.parametrize("flag", ["--help", "-h"])
def test_help(flag):
    result = run(flag)
    assert result.returncode == 0
    assert result.stdout.startswith("Usage: DelphesEventDisplay [options] config_file input_file")
    for option in OPTIONS:
        assert option in result.stdout
    # hints on the modules to use for the detector geometry
    for module in ("ParticlePropagator", "ChargedHadronTrackingEfficiency", "MuonEfficiency", "SimpleCalorimeter"):
        assert module in result.stdout


def test_help_wins_over_other_arguments(sample):
    result = run(CMS_CARD, sample, "--help")
    assert result.returncode == 0
    assert "Usage:" in result.stdout


@pytest.mark.parametrize("args, message", [
    ((), "missing arguments"),
    ((CMS_CARD,), "missing arguments"),
    ((CMS_CARD, CMS_CARD, CMS_CARD), "too many arguments"),
])
def test_wrong_number_of_arguments(args, message):
    result = run(*args)
    assert result.returncode == 1
    assert f"** ERROR: {message}" in result.stderr
    assert "Usage:" in result.stderr


def test_unknown_option(sample):
    result = run("--tkRadiusFrom=ParticlePropagator", CMS_CARD, sample)
    assert result.returncode == 1
    assert "** ERROR: unknown option --tkRadiusFrom=ParticlePropagator" in result.stderr


def test_option_without_value():
    result = run(CMS_CARD, "--event")
    assert result.returncode == 1
    assert "** ERROR: option --event needs a value" in result.stderr


def test_missing_files(sample, tmp_path):
    missing = tmp_path / "missing.root"
    result = run(CMS_CARD, missing)
    assert result.returncode == 1
    assert f"** ERROR: cannot read {missing}" in result.stderr
    result = run(tmp_path / "missing.tcl", sample)
    assert result.returncode == 1
    assert "cannot read" in result.stderr


@pytest.mark.parametrize("event", ["abc", "-1", "3x"])
def test_invalid_event_number(sample, event):
    result = run(f"--event={event}", CMS_CARD, sample)
    assert result.returncode == 1
    assert "** ERROR: invalid event number" in result.stderr


@pytest.mark.parametrize("calorimeters", ["ECal,NoSuchModule", "TrackingEfficiency"])
def test_calorimeter_without_binning_is_refused(sample, calorimeters):
    result = run(f"--calo-binning-from={calorimeters}", CMS_CARD, sample)
    assert result.returncode == 1
    assert "::EtaPhiBins in the card: not a calorimeter" in result.stderr


def test_detector_modules_found_in_the_card(sample, start_display):
    display = start_display(CMS_CARD, sample)
    display.window_url()
    assert ("** Detector geometry: tracker volume from ParticlePropagator, tracker coverage from "
            "ChargedHadronTrackingEfficiency, muon acceptance from MuonEfficiency, calorimeter binning from ECal,HCal") in display.output()
    assert "WARNING" not in display.output()


def test_wrong_modules_give_warnings(sample, start_display):
    display = start_display("--tk-volume-from=NoPropagator", "--tk-coverage-from", "NoTracking",
                            "--muon-acceptance-from=NoMuons", CMS_CARD, sample)
    display.window_url()
    output = display.output()
    assert "** WARNING: no NoPropagator::Radius in the card" in output
    assert "** WARNING: no NoTracking::EfficiencyFormula in the card" in output
    assert "** WARNING: no NoMuons::EfficiencyFormula in the card" in output
    assert "tracker volume from NoPropagator, tracker coverage from NoTracking, muon acceptance from NoMuons" in output


def test_server_mode_prints_the_address(sample, start_display):
    display = start_display(CMS_CARD, sample)
    assert display.window_url().startswith(f"http://localhost:{display.port}/win1/")
    assert "** Web server mode: open the address printed below in a browser" in display.output()


@pytest.mark.parametrize("form", [("--event=3",), ("--event", "3")])
def test_first_event(sample, start_display, form):
    display = start_display(*form, CMS_CARD, sample)
    display.window_url()
    assert display.wait_for(r"\*\* Loaded event 3")


def test_first_event_beyond_the_file(sample, start_display):
    display = start_display("--event=100", CMS_CARD, sample)
    display.window_url()
    assert display.wait_for(r"\*\* No such event: 100 \(the file has 10 events\)")


def test_summary_at_start(sample, start_display):
    display = start_display("--summary", CMS_CARD, sample)
    assert display.window_url(window=2)


def test_ctrl_c_stops_the_program(sample, start_display):
    display = start_display(CMS_CARD, sample)
    display.window_url()
    display.process.send_signal(signal.SIGINT)
    assert display.wait_exit(15) is not None
