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


def get_mission_icaro_raw_data(self):
        self.ground_tests = {
            "M_calib": array([
                [1.05, 0.02, -0.01],
                [0.01, 0.98, 0.03],
                [-0.02, 0.01, 1.02]
            ], dtype=float),
            "V_measured": array([15.2, -4.5, 98.1], dtype=float),
            "q_tunnel": array([500, 1000, 1500, 2000, 2500, 3000], dtype=float),
            "F_drag": array([12.1, 25.3, 37.8, 51.0, 62.5, 76.2], dtype=float),
        }

        self.atmosphere = {
            "altitudes": array([0, 500, 1000, 1500, 2000, 2500], dtype=float),
            "densities": array([1.225, 1.167, 1.112, 1.058, 1.007, 0.957], dtype=float),
        }

        self.telemetry = {
            "time": linspace(0, 8, 17),
            "x": array([0, 48, 93, 137, 178, 218, 256, 292, 326, 359, 390, 419, 448, 474, 500, 524, 547], dtype=float),
            "y": array([0, 85, 160, 225, 280, 325, 360, 385, 400, 405, 400, 385, 360, 325, 280, 225, 160], dtype=float),
        }


# ------------------------------------------------------------------------
# STAGE 1: GROUND CALIBRATION (Sections 1 and 2)
# ------------------------------------------------------------------------
def ground_calibration(self)
    """Solves accelerometer decoupling and wind tunnel aerodynamic drag."""
    #SECTION 1
    """This function is responsible for solving linear systems;
    it uses the Jacobi method to calibrate the atmospheric probe's
    launch platform and obtain the acceleration in each of its directions"""
    aceleration_array=  my_Jacobi(self.ground_tests["M_calib"],self.ground_tests["V_measured"])
    acceleration_magnitude = my_norm(aceleration_array)
   
    #SECTION 2
    """Section 2: This function calculates the probe's drag area parameter (C_D * A) in square meters 
    by fitting a straight line to the experimental data from the wind tunnel.
    Physical check: (todavia no lo he hecho, duda para clase)
        Aerodynamic Characterization (Linear Regression F_D = (C_D * A) * q).
    Determines the aerodynamic drag area parameter (C_D * A) in m^2 from wind tunnel data.
    """
    slope, cd_area_prop, r_squared = least_squares_method(self.ground_tests["q_tunnel"], self.ground_tests["F_drag"])

    #Graphics
    q_fine = linspace(0.0, max(q_tunel) * 1.1, 100)
    f_drag_fit = cd_area_prop * q_fine
    return acceleration_magnitude, aceleration_array, slope, cd_area_prop, r_squared, q_fine,f_drag_fit 
#        "cd_area": float(cd_area_prop), #Aerodynamic drag area parameter  calculated from a proportional linear fit through the origin
#        "slope": float(slope), #Slope of the standard linear regression line when allowing a non-zero intercept
#        "r_squared": float(r_squared), #showing how well the straight line fits the wind tunnel data.
#        "q_fine": q_fine,
#        "f_drag_fit": f_drag_fit,

# -------------------------------------------------------------------------
# STAGE 2: FLIGHT DYNAMICS AND ATMOSPHERE (Sections 3, 4, and 5)
# ------------------------------------------------------------------------

    def analyze_atmospheric_flight(self):
    """Evaluates ISA air density, radar kinematics, and dissipated drag energy."""
    #SECTION 3
    """This function calculates the density of the maximum height h=405 m through 
    interpolation; to do so, it first finds the two values between which thisvalue occurs 
    and subsequently applies the interpolation"""
    rho_linear = interpolar(h, self.atmosphere["altitudes_isa"], self.atmosphere["densidades_isa"])
    #Graphics
    h_curve =linspace(min(self.atmosphere["altitudes_isa"]), max(self.atmosphere["altitudes_isa"], 200)
    d_curve = interpolar(h_curve,self.atmosphere["altitudes_isa"], self.atmosphere["densidades_isa"])
    return rho_linear,h_curve,d_curve
# ------------------------------------------------------------------------
# STAGE 3: DESCENT AND IMPACT PREDICTION (Section 6)
# ------------------------------------------------------------------------
# SECTION 6
def impact_prediction(speed= 35):
    """This function calculates the roots (x-intercepts) of the function based on the Newton-Raphson and bisection methods.
    It allows us to determine the exact moment when the atmospheric probe will touch down, measured in seconds."""
    t_impact = my_roots(f,dxfx)
    # graphich
    t_final = t_impact * 1.15
    if t_final < 18.0:
        t_final = 18.0
    t_curve = linspace(5.0, t_final, 200)
    y_curve = f(t_curve, v_descent)

    return t_impact, t_curve, y_curve
    

