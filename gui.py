# *******************************************************************
# MISSION ICARO - GRAPHICAL USER INTERFACE
# Description: Interactive dashboard of the six mission sections.
# All physical and mathematical results come from physics and my_math.
# *******************************************************************
import matplotlib.pyplot as plt
from matplotlib.widgets import RadioButtons, Slider
import physics
from my_math import my_interpolate


# SECTION 1: Launch pad calibration

def draw_calibration(ax, s1):
    a = s1["acceleration_array"]
    ax.bar(["ax", "ay", "az"], a,
           color=["#3979a8", "#3979a8", "#d97732"], width=0.55)
    ax.axhline(0, color="gray", linewidth=0.8)
    ax.set_ylabel("Aceleración (m/s²)")
    ax.set_title("1. Calibración del acelerómetro", loc="left")
    return (f"ax = {a[0]:.4f}   |   ay = {a[1]:.4f}   |   az = {a[2]:.4f} m/s²\n"
            f"Módulo de la aceleración: {s1['acceleration_magnitude']:.4f} m/s²\n"
            "El signo indica el sentido de cada componente respecto a su eje.")


# SECTION 2: Aerodynamic characterization

def draw_aerodynamics(ax, ground_tests, s1):
    ax.scatter(ground_tests["q_tunnel"], ground_tests["F_drag"],
               color="#d97732", label="Datos del túnel", zorder=3)
    ax.plot(s1["q_fine"], s1["f_drag_fit"],
            color="#3979a8", label="Recta de ajuste")
    ax.set_xlabel("Presión dinámica (Pa)")
    ax.set_ylabel("Fuerza de resistencia (N)")
    ax.set_title("2. Caracterización aerodinámica", loc="left")
    ax.legend(loc="upper left")
    return (f"Cd · A = {s1['cd_area']:.6f} m²   |   Intercepto = {s1['intercept']:.4f} N\n"
            f"R² = {s1['r_squared']:.5f}\n"
            "La pendiente relaciona el aumento de fuerza con la presión dinámica.")


# SECTION 3: Atmospheric model

def draw_atmosphere(ax, atmosphere, s2, h):
    # Use the original density for the nominal apogee, and the same
    # interpolation function for any other altitude selected by the user.
    if h == s2["max_height"]:
        rho = s2["rho_linear"]
    else:
        rho = my_interpolate(h, atmosphere["altitudes"], atmosphere["densities"])

    ax.plot(s2["h_curve"], s2["d_curve"], color="#3979a8",
            label="Interpolación lineal")
    ax.scatter(atmosphere["altitudes"], atmosphere["densities"],
               color="#3979a8", label="Tabla ISA", zorder=3)
    ax.scatter([h], [rho], color="#d97732", s=70,
               label="Altitud seleccionada", zorder=4)
    ax.axvline(h, color="#d97732", linestyle="--", linewidth=0.9)
    ax.set_xlabel("Altitud (m)")
    ax.set_ylabel("Densidad (kg/m³)")
    ax.set_title("3. Modelo atmosférico local", loc="left")
    ax.legend(loc="upper right")
    return (f"Altitud seleccionada: {h:.0f} m   |   Densidad: {rho:.6f} kg/m³\n"
            f"Apogeo original: {s2['max_height']:.0f} m; densidad original: {s2['rho_linear']:.6f} kg/m³\n"
            "La densidad disminuye al aumentar la altitud. El Slider solo explora esta vista.")


# SECTION 4: Kinematics from telemetry

def draw_kinematics(ax, telemetry, s2):
    t = telemetry["time"]
    ax.plot(t, s2["x_speed"], "o-", color="#3979a8", label="vx", markersize=3)
    ax.plot(t, s2["y_speed"], "o-", color="#258674", label="vy", markersize=3)
    ax.plot(t, s2["magnitude_speed"], "o-", color="#d97732", label="|v|", markersize=3)
    ax.axhline(0, color="gray", linewidth=0.8)
    ax.set_xlabel("Tiempo (s)")
    ax.set_ylabel("Velocidad (m/s)")
    ax.set_title("4. Cinemática a partir de telemetría", loc="left")
    ax.legend(loc="upper center")
    return (f"Velocidad inicial: {s2['magnitude_speed'][0]:.2f} m/s   |   "
            f"Mínima: {s2['min_magnitude_speed']:.2f} m/s\n"
            f"Componentes iniciales: vx = {s2['x_speed'][0]:.2f}; vy = {s2['y_speed'][0]:.2f} m/s\n"
            "vy positiva indica ascenso; vy negativa indica descenso.")


# SECTION 5: Dissipated energy

def draw_energy(ax, telemetry, s2):
    t = telemetry["time"]
    power = s2["aero_power_t"] / 1000  # W -> kW, only a change of units
    ax.plot(t, power, "o-", color="#3979a8", markersize=4, label="Potencia aerodinámica")
    # The shaded area illustrates the integral, not a second integration method.
    ax.fill_between(t, power, 0, color="#3979a8", alpha=0.18)
    ax.set_xlabel("Tiempo (s)")
    ax.set_ylabel("Potencia (kW)")
    ax.set_ylim(bottom=0)
    ax.set_title("5. Energía disipada por la atmósfera", loc="left")
    ax.legend(loc="upper right")
    return (f"Energía disipada: {s2['dissipated_energy'] / 1000:.2f} kJ (Simpson)\n"
            "Representa la energía mecánica perdida por la resistencia del aire.\n"
            "El sombreado ilustra la integral de la potencia durante la telemetría.")


# SECTION 6: Ground impact prediction

def draw_impact(ax, s3):
    ax.plot(s3["t_curve"], s3["y_curve"], color="#3979a8", label="Modelo de descenso")
    ax.axhline(0, color="gray", linewidth=0.8, label="Nivel del suelo")
    ax.scatter([s3["t_impact"]], [0], color="#d97732", s=70,
               zorder=3, label="Raíz del modelo")
    ax.set_xlabel("Tiempo (s)")
    ax.set_ylabel("Altitud (m)")
    ax.set_title("6. Predicción del impacto", loc="left")
    ax.legend(loc="upper right")
    return (f"Tiempo de impacto estimado: {s3['t_impact']:.6f} s\n"
            f"Parámetro de descenso del modelo: {s3['v_descent']:.1f} m/s\n"
            "La raíz de la función de altitud representa el instante previsto de llegada al suelo.")


# DASHBOARD: Create one window, menu and interactive control.

def create_dashboard():
    # Load the original data separately: my_gauss modifies its input arrays.
    raw_data = physics.get_mission_icaro_raw_data()
    results = physics.run_mission_pipeline()
    s1 = results["stage1"]
    s2 = results["stage2"]
    s3 = results["stage3"]
    ground_tests = raw_data["ground_tests"]
    atmosphere = raw_data["atmosphere"]
    telemetry = raw_data["telemetry"]

    # fig is the whole window. Each ax is an area inside that window.
    fig = plt.figure(figsize=(11, 6.5), facecolor="#f1f5f9")
    fig.canvas.manager.set_window_title("Misión ÍCARO-2810 | Dashboard")
    fig.text(0.035, 0.94, "MISIÓN ÍCARO-2810", fontsize=22, weight="bold", color="#18334c")
    fig.text(0.035, 0.90, "Análisis de datos de vuelo  /  ETSIAE - UPM", fontsize=10, color="#52677b")

    # add_axes([left, bottom, width, height]) uses fractions of the figure.
    ax_menu = fig.add_axes([0.035, 0.32, 0.22, 0.48], facecolor="white")
    ax_menu.set_title("APARTADOS", loc="left", fontsize=11, weight="bold", pad=12)
    ax = fig.add_axes([0.34, 0.36, 0.61, 0.49])
    ax_info = fig.add_axes([0.32, 0.13, 0.65, 0.14], facecolor="white")
    ax_slider = fig.add_axes([0.43, 0.055, 0.41, 0.035])

    sections = ("1. Calibración", "2. Aerodinámica", "3. Atmósfera",
                "4. Cinemática", "5. Energía", "6. Impacto")
    radio = RadioButtons(ax_menu, sections, active=0, activecolor="#3979a8")
    slider = Slider(ax_slider, "Altitud (m)",
                    atmosphere["altitudes"][0], atmosphere["altitudes"][-1],
                    valinit=s2["max_height"], valstep=5, valfmt="%0.0f",
                    color="#3979a8")

    # Called when a different section is selected or the Slider moves.
    def update(section):
        ax.clear()
        ax_info.clear()
        ax_info.set_axis_off()
        # The altitude control is only available in Section 3.
        is_atmosphere = section == sections[2]
        ax_slider.set_visible(is_atmosphere)
        slider.set_active(is_atmosphere)

        if section == sections[0]:
            info = draw_calibration(ax, s1)
        elif section == sections[1]:
            info = draw_aerodynamics(ax, ground_tests, s1)
        elif section == sections[2]:
            info = draw_atmosphere(ax, atmosphere, s2, slider.val)
        elif section == sections[3]:
            info = draw_kinematics(ax, telemetry, s2)
        elif section == sections[4]:
            info = draw_energy(ax, telemetry, s2)
        elif section == sections[5]:
            info = draw_impact(ax, s3)

        ax.set_axisbelow(True)
        ax.grid(True, alpha=0.20)
        ax_info.text(0.01, 0.96, "RESULTADOS E INTERPRETACIÓN", transform=ax_info.transAxes,
                     fontsize=10, weight="bold", color="#18334c", va="top")
        ax_info.text(0.01, 0.70, info, transform=ax_info.transAxes,
                     fontsize=10, color="#263e53", va="top", linespacing=1.5)
        fig.canvas.draw_idle()

    def update_slider(value):
        # The Slider sends a number, while update() expects a section name.
        if radio.value_selected == sections[2]:
            update(sections[2])

    radio.on_clicked(update)
    slider.on_changed(update_slider)
    update(sections[0])  # Show the first section at startup.

    # Return the widgets as well so their callbacks remain active.
    return fig, radio, slider


def show_dashboard():
    fig, radio, slider = create_dashboard()
    plt.show()  # Open the interactive window until the user closes it.