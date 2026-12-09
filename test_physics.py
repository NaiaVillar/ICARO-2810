# ****************************************************************************
# MISSION ICARO - FUNCTIONAL TESTS (PHYSICS)
# Module: test_physics.py
# ****************************************************************************

from numpy import dot
from numpy.testing import assert_allclose

import physics


def test_section_1_ground_calibration():
    """
    Verify accelerometer calibration.
    """

    raw = physics.get_mission_icaro_raw_data()
    results = physics.ground_calibration(raw["ground_tests"])

    acceleration = results["acceleration_array"]

    reconstructed_v = dot(
        raw["ground_tests"]["M_calib"],
        acceleration
    )

    assert_allclose(
        reconstructed_v,
        raw["ground_tests"]["V_measured"],
        rtol=1e-6,
        atol=1e-6
    )

    assert results["acceleration_magnitude"] > 90


def test_section_2_aerodynamic_regression():
    """
    Verify drag coefficient calculation.
    """

    raw = physics.get_mission_icaro_raw_data()
    results = physics.ground_calibration(raw["ground_tests"])

    assert results["cd_area"] > 0
    assert results["r_squared"] > 0.99


def test_section_3_density_interpolation():
    """
    Verify interpolated density at maximum altitude.
    """

    raw = physics.get_mission_icaro_raw_data()

    stage1 = physics.ground_calibration(raw["ground_tests"])

    stage2 = physics.analyze_atmospheric_flight(
        raw["atmosphere"],
        raw["telemetry"],
        stage1
    )

    assert stage2["rho_linear"] < 1.225
    assert stage2["rho_linear"] > 1.16


def test_section_4_flight_kinematics():
    """
    Verify velocity calculation.
    """

    raw = physics.get_mission_icaro_raw_data()

    stage1 = physics.ground_calibration(raw["ground_tests"])

    stage2 = physics.analyze_atmospheric_flight(
        raw["atmosphere"],
        raw["telemetry"],
        stage1
    )

    assert len(stage2["magnitude_speed"]) == len(raw["telemetry"]["time"])

    # Apogee is around the middle of the trajectory
    assert abs(stage2["y_speed"][9]) < 1


def test_section_5_energy_calculation():
    """
    Verify dissipated energy.
    """

    results = physics.run_mission_pipeline()

    energy = results["stage2"]["dissipated_energy"]

    assert energy > 0


def test_section_6_impact_prediction():
    """
    Verify impact prediction.
    """

    results = physics.impact_prediction()

    assert results["t_impact"] > 5
    assert results["t_impact"] < 30


def run_all_tests():

    tests = (
        test_section_1_ground_calibration,
        test_section_2_aerodynamic_regression,
        test_section_3_density_interpolation,
        test_section_4_flight_kinematics,
        test_section_5_energy_calculation,
        test_section_6_impact_prediction,
    )

    for test in tests:
        test()
        print(f"[PASS] {test.__name__}")

    print(f"\nAll {len(tests)} physics tests are correct.\n")


if __name__ == "__main__":
    run_all_tests()