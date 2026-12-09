# *******************************************************************
#MISION ICARO - Ballistic Trajectory Analysis with Aerodynamic Drag
#DESCRIPTION:The upcoming atmospheric probe launch will be a remarkable 
#            breakthrough in human history. Nevertheless, the massive amount 
#            amount of critical information presented in complex terminology  
#            will pose an obstacle to the general public's understanding. 
#            The ÍCARO mission aims to translate it into simpler and more 
#            understandable information.

import physics
import test_my_math
import test_physics
import gui


def main():
    """Run the physics mission report and both project test suites."""
    results = physics.run_mission_pipeline()
    physics.print_engineering_report(results)

    print("\n* MATH VALIDATION *")
    test_my_math.run_all_tests()

    print("\n* PHYSICS VALIDATION *")
    test_physics.run_all_tests()

    gui.show_dashboard()


if __name__ == "__main__":
    main()