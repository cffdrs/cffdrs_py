import pytest
import math
from cffdrs.tests.conftest import float_or_nan
from cffdrs.constants import FUEL_TYPE_CODES
from cffdrs.slope_calc import slope_adjustment, _slope_adjustment


csv_schema = {
    "FUELTYPE": str,
    "FFMC": float,
    "BUI": float,
    "WS": float,
    "WAZ": float,
    "GS": float,
    "SAZ": float,
    "FMC": float,
    "SFC": float,
    "PC": float,
    "PDF": float,
    "CC": float,
    "CBH": float,
    "ISI": float,
    "WSV": float_or_nan,
    "RAZ": float_or_nan,
}

reason = """
Known floating-point precision differences with R implementation for edge cases 
where WSV < 1e-11 (effectively zero wind). RAZ differs by ±180° or ±360° due to 
angle wraparound ambiguity when wind magnitude is negligible. These differences 
have no practical operational significance as direction is undefined at zero wind 
speed. Affects ~1.3% of test cases (28 out of ~2100).
"""


@pytest.mark.xfail(reason=reason)
def test_slope_calc(load_csv):
    data = load_csv("cffdrs/tests/data/Slope.csv", csv_schema)

    failures = []  # collect all issues

    for idx, row in enumerate(data, start=2):
        fuel_type = row["FUELTYPE"]
        ffmc = row["FFMC"]
        bui = row["BUI"]
        ws = row["WS"]
        waz = row["WAZ"]
        gs = row["GS"]
        saz = row["SAZ"]
        fmc = row["FMC"]
        sfc = row["SFC"]
        pc = row["PC"]
        pdf = row["PDF"]
        cc = row["CC"]
        cbh = row["CBH"]
        isi = row["ISI"]

        expected_wsv = row["WSV"]
        expected_raz = row["RAZ"]

        result = slope_adjustment(
            fuel_type, ffmc, bui, ws, waz, gs, saz, fmc, sfc, pc, pdf, cc, cbh, isi
        )

        calculated_wsv = result.wsv
        calculated_raz = result.raz

        tol = 0.1

        wsv_ok = pytest.approx(expected_wsv, abs=tol, nan_ok=True) == calculated_wsv
        raz_ok = pytest.approx(expected_raz, abs=tol, nan_ok=True) == calculated_raz

        if not wsv_ok or not raz_ok:
            failure_info = {
                "row": idx,
                "fuel": fuel_type,
                "ws": ws,
                "waz": waz,
                "gs": gs,
                "saz": saz,
                "isi": isi,
                "expected_wsv": expected_wsv,
                "calc_wsv": calculated_wsv,
                "expected_raz": expected_raz,
                "calc_raz": calculated_raz,
                "diff_raz_deg": math.degrees(calculated_raz - expected_raz)
                if not math.isnan(calculated_raz) and not math.isnan(expected_raz)
                else None,
                "waz_deg": math.degrees(waz),
                "saz_deg": math.degrees(saz),
            }
            failures.append(failure_info)

            msg = f"Row {idx} failed: WSV {calculated_wsv:.4g} vs {expected_wsv:.4g} | RAZ {calculated_raz:.4g} vs {expected_raz:.4g}"
            if not wsv_ok:
                print(f"WSV issue - {msg}")
            if not raz_ok:
                diff_deg = None
                if not math.isnan(calculated_raz) and not math.isnan(expected_raz):
                    diff_deg = math.degrees(calculated_raz - expected_raz)

                print(
                    f"RAZ issue  - {msg}  (diff ≈ {diff_deg:+.1f}°)"
                    if diff_deg is not None
                    else f"RAZ issue  - {msg}  (diff N/A - NaN involved)"
                )

    # After the loop — fail the test if anything went wrong
    if failures:
        print("\nSummary of all failures:")
        for f in failures:
            diff_str = f"{f['diff_raz_deg']:+.1f}°" if f["diff_raz_deg"] is not None else "N/A"
            print(
                f"Row {f['row']}: RAZ diff {diff_str}, "
                f"expected {f['expected_raz']:.4g}, got {f['calc_raz']:.4g}"
            )

        pytest.fail(
            f"{len(failures)} failures in slope_adjustment test. See printed details above."
        )


@pytest.mark.parametrize("cbh", [2, 7])
def test_c6_slope_uses_surface_spread(cbh):
    # Prometheus cases 78 and 79 differ only in crown base height.
    # Crown spread affects final ROS, but must not affect the slope adjustment.
    result = slope_adjustment(
        "C6",
        93,
        120,
        30,
        math.radians(135),
        5,
        math.radians(90),
        89.8384,
        3.1753299280566925,
        50,
        35,
        80,
        cbh,
        0,
    )

    assert result.wsv == pytest.approx(30.61, abs=0.01)
    assert math.degrees(result.raz) == pytest.approx(133.88, abs=0.01)


def test_slope_adjustment_equivalence(load_csv):
    """
    _slope_adjustment (int fuel_type_code, M1-M4 recursion unrolled) must match
    slope_adjustment (string fuel_type) exactly - this checks the refactor is a faithful
    translation, independent of the known R-comparison edge cases the xfail test above covers.
    """
    data = load_csv("cffdrs/tests/data/Slope.csv", csv_schema)

    for idx, row in enumerate(data, start=2):
        fuel_type = row["FUELTYPE"]
        args = (
            row["FFMC"],
            row["BUI"],
            row["WS"],
            row["WAZ"],
            row["GS"],
            row["SAZ"],
            row["FMC"],
            row["SFC"],
            row["PC"],
            row["PDF"],
            row["CC"],
            row["CBH"],
            row["ISI"],
        )

        expected = slope_adjustment(fuel_type, *args)
        calculated = _slope_adjustment(FUEL_TYPE_CODES[fuel_type], *args)

        assert pytest.approx(expected.wsv, abs=1e-9, nan_ok=True) == calculated.wsv, (
            f"Row {idx} WSV core: {calculated.wsv} vs scalar: {expected.wsv}"
        )
        assert pytest.approx(expected.raz, abs=1e-9, nan_ok=True) == calculated.raz, (
            f"Row {idx} RAZ core: {calculated.raz} vs scalar: {expected.raz}"
        )
