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




def get_mission_icaro_raw_data():
    """
    Load the raw instrumentation datasets for the Mission ICARO test flight.
    All quantities are expressed in SI units (except sensor voltage in mV).
    """

TEST_DATA = {
    "M_calib": np.array([
        [1.05,  0.02, -0.01],
        [0.01,  0.98,  0.03],
        [-0.02, 0.01,  1.02]
    ], dtype=float),
    "V_measured": np.array([15.2, -4.5, 98.1], dtype=float),
    "q_tunnel": np.array([500.0, 1000.0, 1500.0, 2000.0, 2500.0, 3000.0]),
    "F_drag": np.array([12.1, 25.3, 37.8, 51.0, 62.5, 76.2])
}

# 2. International Standard Atmosphere - ISA table (Section 3)
ATMOSPHERE_DATA = {
    "altitudes": np.array([0.0, 500.0, 1000.0, 1500.0, 2000.0, 2500.0]),
    "densities": np.array([1.225, 1.167, 1.112, 1.058, 1.007, 0.957])
}

# 3. In-flight radar telemetry logs (Sections 4, 5 & 6)
RADAR_DATA = {
    "time": np.linspace(0.0, 8.0, 17),
    "pos_x": np.array([0, 48, 93, 137, 178, 218, 256, 292, 326, 359, 390, 419, 448, 474, 500, 524, 547], dtype=float),
    "pos_y": np.array([0, 85, 160, 225, 280, 325, 360, 385, 400, 405, 400, 385, 360, 325, 280, 225, 160], dtype=float),
    "v_final_descent": 35.0  # Constant descent speed after deploying the air brake (m/s)
}
#SECTION 1
    def Launchpad_calibration(M_calib, V_medido)
    """This function is responsible for solving linear systems;
    it uses the Jacobi method to calibrate the atmospheric probe's
    launch platform and obtain the acceleration in each of its directions"""
    aceleration_array=  my_Jacobi(M_calib, V_medido)
    acceleration_magnitude = my_norm(aceleration_array)
    return acceleration_magnitude, aceleration_array
    
#SECTION 2
    def characterize_aerodynamic_drag(q_tunel, f_drag_tunel):
    """
        Section 2: This function calculates the probe's drag area parameter (C_D * A) in square meters 
    by fitting a straight line to the experimental data from the wind tunnel.
    Physical check: (todavia no lo he hecho, duda para clase)
        Aerodynamic Characterization (Linear Regression F_D = (C_D * A) * q).
    Determines the aerodynamic drag area parameter (C_D * A) in m^2 from wind tunnel data.
    """
    slope, cd_area_prop, r_squared = least_squares_method(q_tunel, f_drag_tunel)
    #Graphics
    q_fine = linspace(0.0, max(q_tunel) * 1.1, 100)
    f_drag_fit = cd_area_prop * q_fine
    return slope,cd_area_prop, r_squared, q_fine,f_drag_fit 
#        "cd_area": float(cd_area_prop), #Aerodynamic drag area parameter  calculated from a proportional linear fit through the origin
#        "slope_linear": float(slope), #Slope of the standard linear regression line when allowing a non-zero intercept
#        "r_squared": float(r_squared), #showing how well the straight line fits the wind tunnel data.
#        "q_fine": q_fine,
#        "f_drag_fit": f_drag_fit,
    
#SECTION 3
def Local_Atmospheric_Model(h,altitudes_isa, densidades_isa)
"""This function calculates the density of the maximum height h=405 m through 
    interpolation; to do so, it first finds the two values between which thisvalue occurs 
    and subsequently applies the interpolation"""
    rho_linear = interpolar(h, altitudes_isa, densidades_isa)
    #Graphics
    h_curve =linspace(min(altitudes_isa), max(altitudes_isa), 200)
    d_curve = interpolar(h_curve, altitudes_isa, densidades_isa)
    return rho_linear,h_curve,d_curve

# SECTION 6
def impact_prediction(speed):
    """This function calculates the roots (x-intercepts) of the function based on the Newton-Raphson and bisection methods.
    It allows us to determine the exact moment when the atmospheric probe will touch down, measured in seconds."""

    # we take the physics function
    t_impact = my_roots(f,dxfx)
    # graphich
    t_final = t_impact * 1.15
    if t_final < 18.0:
        t_final = 18.0
    t_curve = linspace(5.0, t_final, 200)
    y_curve = f(t_curve, v_descent)

    return t_impact, t_curve, y_curve
    

