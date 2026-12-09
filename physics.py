# ************************************************************************************
# MISSION ICARO - EXERCISE 1: PHYSICAL MODEL & AEROSPACE TELEMETRY - physics
# Description: Core physics and engineering calculations for Mission ICARO
#              (covering all 6 sections of the ballistic analysis)
#              - Section 1: Launch Pad Calibration (Linear System)
#              - Section 2: Aerodynamic Characterization (Linear Regression)
#              - Section 3: Local Atmospheric Model (1D Interpolation)
#              - Section 4: Kinematics from Telemetry (Numerical Differentiation)
#              - Section 5: Energy Dissipated by the Atmosphere (Numerical Integration)
#              - Section 6: Ground Impact Prediction (Root Finding)
#              Imports numerical solvers from my_math.py
# ****************************************************************************************
from numpy import array, exp, linspace, max, min

# Importa tus funciones matemáticas propias
from my_math import (
    calculate_velocities,
    least_squares_method,
    my_gauss,
    my_interpolate,
    my_norm,
    my_roots,
    simpson_method,
)


def get_mission_icaro_raw_data():
    ground_tests = {
        "M_calib": array([
            [1.05, 0.02, -0.01],
            [0.01, 0.98, 0.03],
            [-0.02, 0.01, 1.02]
        ], dtype=float),
        "V_measured": array([15.2, -4.5, 98.1], dtype=float),
        "q_tunnel": array([500, 1000, 1500, 2000, 2500, 3000], dtype=float),
        "F_drag": array([12.1, 25.3, 37.8, 51.0, 62.5, 76.2], dtype=float),
    }

    atmosphere = {
        "altitudes": array([0, 500, 1000, 1500, 2000, 2500], dtype=float),
        "densities": array([1.225, 1.167, 1.112, 1.058, 1.007, 0.957], dtype=float),
    }

    telemetry = {
        "time": linspace(0, 8, 17),
        "x": array([0, 48, 93, 137, 178, 218, 256, 292, 326, 359, 390, 419, 448, 474, 500, 524, 547], dtype=float),
        "y": array([0, 85, 160, 225, 280, 325, 360, 385, 400, 405, 400, 385, 360, 325, 280, 225, 160], dtype=float),
    }

    return {
        "ground_tests": ground_tests,
        "atmosphere": atmosphere,
        "telemetry": telemetry,
    }

# ------------------------------------------------------------------------
# STAGE 1: GROUND CALIBRATION (Sections 1 and 2)
# ------------------------------------------------------------------------
def ground_calibration(ground_tests):
    """Solves accelerometer decoupling and wind tunnel aerodynamic drag."""
#SECTION 1
    """This function is responsible for solving linear systems;
    it uses the Jacobi method to calibrate the atmospheric probe's
    launch platform and obtain the acceleration in each of its directions"""
    acceleration_array = my_gauss(ground_tests["M_calib"], ground_tests["V_measured"])
    acceleration_magnitude = float(my_norm(acceleration_array))
   
    #SECTION 2
    """Section 2: This function calculates the probe's drag area parameter (C_D * A) in square meters 
    by fitting a straight line to the experimental data from the wind tunnel.
    Physical check: (todavia no lo he hecho, duda para clase)
        Aerodynamic Characterization (Linear Regression F_D = (C_D * A) * q).
    Determines the aerodynamic drag area parameter (C_D * A) in m^2 from wind tunnel data"""
    cd_area, intercept, r_squared = least_squares_method(ground_tests["q_tunnel"], ground_tests["F_drag"])

    #Graphics
    q_fine = linspace(0.0, max(ground_tests["q_tunnel"]) * 1.1, 100)       
    f_drag_fit = cd_area * q_fine + intercept
    stage1_results = {
        "acceleration_array": acceleration_array,
        "acceleration_magnitude": acceleration_magnitude,
        "cd_area": float(cd_area),
        "intercept": float(intercept),
        "r_squared": float(r_squared),
        "q_fine": q_fine,
        "f_drag_fit": f_drag_fit,
    }
    return stage1_results 
#        "cd_area": float(cd_area_prop), #Aerodynamic drag area parameter  calculated from a proportional linear fit through the origin
#        "slope": float(slope), #Slope of the standard linear regression line when allowing a non-zero intercept
#        "r_squared": float(r_squared), #showing how well the straight line fits the wind tunnel data.
#        "q_fine": q_fine,
#        "f_drag_fit": f_drag_fit,

# -------------------------------------------------------------------------
# STAGE 2: FLIGHT DYNAMICS AND ATMOSPHERE (Sections 3, 4, and 5)
# ------------------------------------------------------------------------

def analyze_atmospheric_flight(atmosphere,telemetry,stage1_results):
    """Evaluates ISA air density, radar kinematics, and dissipated drag energy."""
 #SECTION 3
    """This function calculates the density of the maximum height h=405 m through 
    interpolation; to do so, it first finds the two values between which thisvalue occurs 
    and subsequently applies the interpolation"""
    max_height = float(max(telemetry["y"]))
    rho_linear = my_interpolate(max_height, atmosphere["altitudes"], atmosphere["densities"])
#Graphics
    h_curve =linspace((min(atmosphere["altitudes"])), (max(atmosphere["altitudes"])), 200)
    d_curve = array([my_interpolate(val, atmosphere["altitudes"], atmosphere["densities"]) for val in h_curve])
#SECTION 4
    """ This function allows us to know the probe's velocity at any given time by differentiating 
        its position and returning the velocity in its x and y components in m/s, as well as its magnitude."""
    x_speed, y_speed, magnitude_speed = calculate_velocities(
        telemetry["time"], telemetry["x"], telemetry["y"]
    )
    #SECTION 5
    drag_force_t = 0.5 * rho_linear * stage1_results["cd_area"] * (magnitude_speed ** 2)
    aero_power_t = drag_force_t * magnitude_speed
    dissipated_energy = simpson_method(telemetry["time"], aero_power_t)
    
    stage2_results = {
        "max_height": max_height,
        "rho_linear": rho_linear,
        "h_curve": h_curve,
        "d_curve": d_curve,
        "x_speed":x_speed,
        "y_speed": y_speed,
        "magnitude_speed": magnitude_speed,
        "min_magnitude_speed": min(magnitude_speed),
        "drag_force_t": drag_force_t,
        "aero_power_t": aero_power_t,
        "dissipated_energy": dissipated_energy,
    }
    return stage2_results
# ------------------------------------------------------------------------
# STAGE 3: DESCENT AND IMPACT PREDICTION (Section 6)
# ------------------------------------------------------------------------
# SECTION 6
def impact_prediction(v_descent=35.0):
    """This function calculates the roots (x-intercepts) of the function based on the Newton-Raphson and bisection methods.
    It allows us to determine the exact moment when the atmospheric probe will touch down, measured in seconds."""
    def f(t):
        return 400.0 - v_descent * (t - 5.0) - 150.0 * exp(-0.2 * (t - 5.0))

    def dxfx(t):
        return -v_descent + 30.0 * exp(-0.2 * (t - 5.0))
            
    t_impact = float(my_roots(f, dxfx))

    # GRAPHIC
    t_final = t_impact * 1.15
    if t_final < 18.0:
            t_final = 18.0

    t_curve = linspace(5.0, t_final, 200)
    y_curve = f(t_curve)

    stage3_results = {
        "v_descent": float(v_descent),
        "t_impact": t_impact,
        "t_curve": t_curve,
        "y_curve": y_curve,
    }
    return stage3_results

# ------------------------------------------------------------------------
# REPORT
# ------------------------------------------------------------------------
        
def run_mission_pipeline(v_descent=35.0):
    """Sequentially executes the data loading and the 3 flight stages"""
    raw_data = get_mission_icaro_raw_data()
    results = {}
    results["stage1"] = ground_calibration(raw_data["ground_tests"])
    results["stage2"] = analyze_atmospheric_flight(raw_data["atmosphere"], raw_data["telemetry"], results["stage1"])
    results["stage3"] = impact_prediction(v_descent=v_descent)
    return results

def print_engineering_report(results):
    """Imprime el informe técnico leyendo de self.results."""
    s1 = results["stage1"]
    s2 = results["stage2"]
    s3 = results["stage3"]

    print("=" * 72)
    print(" MISSION ICARO - TELEMETRY & FLIGHT DYNAMICS ENGINEERING REPORT")
    print("=" * 72)

    print(
        f"[Section 1 - Accelerometer Calibration]\n"
        f"  Decoupled acceleration : a = [{s1['acceleration_array'][0]:.4f}, {s1['acceleration_array'][1]:.4f}, {s1['acceleration_array'][2]:.4f}] m/s^2\n"            
        f"  Total magnitude        : |a| = {s1['acceleration_magnitude']:.4f} m/s^2 (~{s1['acceleration_magnitude'] / 9.81:.2f} g)\n"
    )

    print(
        f"[Section 2 - Aerodynamic Drag Characterization]\n"
        f"  Drag area (Cd * A)     : {s1['cd_area']:.6f} m^2, we can approximate by a straight line at a percentage of(R^2 = {s1['r_squared']:.5f})\n"
    )

    print(
        f"[Section 3 - Local ISA Atmospheric Model]\n"
        f"  Density at apogee      : rho = {s2['rho_linear']:.6f} kg/m^3 at h = {s2['max_height']:.1f} m\n"
    )
    print(
        f"[Section 4 -  Kinematics from Telemetry]\n"
        f" The minimun velocity is {s2['min_magnitude_speed']:.6f} m/sits x-component of the launch speed is: {s2['x_speed'][0]:.4f} m/s and the y-component {s2['y_speed'][0]:.4f} m/s, while its magnitude is {s2['magnitude_speed'][0]:.4f} m/s\n"
    )
    print(
        f"[Section 5 - Dissipated Drag Energy ]\n"
        f"  Dissipated work        : {s2['dissipated_energy']/1e3:.2f} kJ (Simpson)\n"
    )
    print(
        f"[Section 6 - Ground Impact Prediction]\n"
        f"  Descent velocity       : v_descent = {s3['v_descent']:.1f} m/s\n"
        f"  Predicted impact time  : t_impact = {s3['t_impact']:.6f} s\n"
    )
    print("=" * 72)
# ------------------------------------------------------------------------
# MAIN EXECUTION BLOCK
# ------------------------------------------------------------------------
if __name__ == "__main__":
    # 1. Run all mission stages (with the default descent speed of 35 m/s)
    results = run_mission_pipeline(v_descent=35.0)
    # 2. Print the engineering report with physical interpretations to the console
    print_engineering_report(results)
