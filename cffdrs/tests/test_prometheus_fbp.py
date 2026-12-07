"""Compare FBP results with the supplied Prometheus reference values."""

import csv
import math
from pathlib import Path

import pytest

from cffdrs.fbp import fbp
from cffdrs.models import FBPInput


DATA = Path(__file__).resolve().parent / "data" / "prometheus_test_cases"
TOLERANCE = 0.01

# CSV headers match the Python fields. Select the fields to compare in each mode.
PRIMARY = ("ros", "hfi", "tfc", "sfc", "cfc", "cfb", "raz", "fd")
ACCELERATION = ("hrost", "frost", "brost", "dh", "df", "db", "lbt")
INPUT_FIELDS = (
    "ffmc",
    "bui",
    "ws",
    "wd",
    "gs",
    "aspect",
    "lat",
    "lon",
    "elv",
    "dj",
    "pc",
    "pdf",
    "gfl",
    "cbh",
)


def read_cases(filename):
    # Match rows by case ID, not their position in the CSV.
    with (DATA / filename).open(newline="", encoding="utf-8") as source:
        return {int(row["id"]): row for row in csv.DictReader(source)}


def make_input(row, mode):
    # Convert numeric strings and use FBPInput defaults for NA values.
    args = {field: float(row[field]) for field in INPUT_FIELDS if row[field] != "NA"}
    args.update(
        id=row["id"],
        fuel_type=row["fuel_type"],
        # Convert the workbook's minutes to hours.
        hr=float(row["t"]) / 60,
        # 0 selects equilibrium spread. 1 enables acceleration.
        accel=int(mode == "acceleration"),
    )
    if row["cc"] != "NA":
        # C-7 uses c7_cc. Grass fuels use cc.
        args["c7_cc" if row["fuel_type"] == "C-7" else "cc"] = float(row["cc"])
    return FBPInput(**args)


# Load the exported CSVs once when pytest imports this module.
INPUTS = read_cases("inputs.csv")
OUTPUTS = {
    "equilibrium": read_cases("equilibrium_outputs.csv"),
    "acceleration": read_cases("acceleration_outputs.csv"),
}


# Each case runs once for equilibrium and once for acceleration.
@pytest.mark.parametrize("mode", OUTPUTS)
@pytest.mark.parametrize(
    "case", INPUTS, ids=[f"case-{case}-{row['fuel_type']}" for case, row in INPUTS.items()]
)
def test_prometheus_reference(case, mode):
    row = INPUTS[case]
    expected = OUTPUTS[mode][case]
    # The input and reference rows must describe the same fuel.
    assert row["fuel_type"] == expected["fuel_type"], (
        f"Reference data mismatch: {mode}, case {case}, "
        f"input fuel={row['fuel_type']}, reference fuel={expected['fuel_type']}. "
        "Check the workbook case IDs. No calculation compared."
    )
    if row["fuel_type"] == "NA":
        pytest.skip("FuelType=NA has no numeric reference outputs and is not a supported fuel")
    # Excel gives LBt=0 even when the acceleration outputs are blank.
    # Ignore LBt when checking for missing reference data.
    if mode == "acceleration" and all(
        expected[field] == "" for field in ACCELERATION if field != "lbt"
    ):
        pytest.skip("Acceleration references are blank. The Excel formula gives LBt=0.")

    # Request primary and secondary outputs. fbp returns a list even for one input.
    result = fbp(make_input(row, mode), output="All")[0]
    failures = []
    fields = PRIMARY if mode == "equilibrium" else ACCELERATION
    for field in fields:
        actual = getattr(result, field)
        if field == "fd":
            # Match fire descriptions exactly. NA means no description.
            reference = None if expected[field] == "NA" else expected[field]
            if actual != reference:
                failures.append(f"{field}: expected={reference!r}, actual={actual!r}")
            continue
        reference = float(expected[field])
        if field == "cfb":
            # The workbook stores CFB as a percentage. Python returns a fraction.
            actual *= 100
        difference = actual - reference
        if field == "raz":
            # Use the shortest angular difference so 0 and 360 degrees agree.
            difference = (difference + 180) % 360 - 180
        # Fail on nonfinite values or differences above the absolute tolerance.
        if not math.isfinite(actual) or abs(difference) > TOLERANCE:
            failures.append(
                f"{field}: expected={reference}, actual={actual}, difference={difference}"
            )
    # Report all differences for this case in one failure message.
    assert not failures, (
        f"Investigate {mode}, case {case}, fuel={row['fuel_type']}, inputs={row}\n"
        + "\n".join(failures)
    )
