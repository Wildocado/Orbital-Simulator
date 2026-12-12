"""
Main execution script for the Orbital Mechanics Simulator.
Interactive version with 3D trajectory visualization using Matplotlib.
"""

"""
EXAMPLES OF CLOSED AND OPEN ORBITS FOR TESTING:

1. Closed Orbit (Elliptical):
   - Input altitude: 500 km
   - Input v0: 7600 m/s
   - State: Closed (escape = False)
   - Local escape velocity: ~10,771.3 m/s
   - Specific orbital energy (epsilon): -2.91 x 10^7 m^2/s^2
   - Specific Angular Momentum momentum (h): 5.22 x 10^10 m^2/s
   - Eccentricity (e): ~0.0043
   - Semi-major axis (a): ~6,841.5 km
   - Perigee distance (rp): ~6,812.0 km (Alt: ~441.0 km)
   - Apogee distance (ra): ~6,871.0 km (Alt: ~500.0 km)
   - Orbital period: ~5,625.4 seconds (~93.8 minutes)

2. Open Orbit (Hyperbolic):
   - Input altitude: 500 km
   - Input v0: 12000 m/s
   - State: Open / Hyperbolic (escape = True)
   - Local escape velocity: ~10,771.3 m/s
   - Specific orbital energy (epsilon): +1.40 x 10^7 m^2/s^2
   - Specific Angular Momentum (h): 8.25 x 10^10 m^2/s
   - Eccentricity (e): ~1.482
   - Semi-major axis (a): ~-14,244.4 km
   - Perigee distance (rp): ~6,871.0 km (Alt: ~500.0 km)
   - Apogee and Orbital period: None
"""


import numpy as np
import matplotlib.pyplot as plt
from time import monotonic
from matplotlib.widgets import Button, TextBox
from scipy.integrate import solve_ivp
from constants import *
from physics import *

class MissionData: #Empty class used to store mission Data
    pass

def run_interactive_simulation() -> MissionData: #Main function
    """
    Main function, responsible for calling other functions and getting inputs.
    Prompts the user for an orbit altitude, sets up the state vector,
    propagates the trajectory for one full orbital period, and plots the results in 3D.
    Then allows for orbital maneuvers
    """

    #defines data class to store mission parameters and results
    data = MissionData()

    # Pop-up interface for v0 and r0 inputs
    
    popup_fig = plt.figure(figsize=(7.2, 3.5))
    popup_fig.canvas.manager.set_window_title("Initial Orbit Parameters")
    
    popup_fig.text(
    0.08, 0.80, "INITIAL ORBIT INPUT", fontsize=11, fontweight="bold", color="navy" )
    
    # Altitute and r0 Axis for input
    ax_alt = popup_fig.add_axes([0.52, 0.52, 0.40, 0.14])
    ax_v0 = popup_fig.add_axes([0.52, 0.30, 0.40, 0.14])
    
    tb_alt = TextBox(ax_alt, "Please Input altitude form earth's surface [km]: ", initial="500.0") 
    tb_v0 = TextBox(ax_v0, "Please Input initial tangent velocity [m/s]: ", initial="7600.0")
    ax_sub = popup_fig.add_axes([0.55, 0.06, 0.34, 0.15])
    btn_sub = Button(ax_sub, "Submit") #Submit button for confirming input
    
    initial_submit = False  

    def initial_input(event):
        nonlocal initial_submit
        try:
            data.altitude_km = float(tb_alt.text.strip().replace(",", "."))
            data.v0 = float(tb_v0.text.strip().replace(",", "."))
            
            if data.v0 <= 0:
                print("Error: Velocity must be greater than zero.")
            elif data.altitude_km <= 0:
                print("Error: Altitude must be greater than zero.")
            else:
                initial_submit = True
                plt.close(popup_fig)
                
        except ValueError:
            print("Error: Please enter valid numerical values.") 
            
    btn_sub.on_clicked(initial_input)
    popup_fig.canvas.draw()
    plt.show()
    
    if initial_submit == False:
        print("Exiting program...")
        return
    
    
    # Convert km to meters
    data.altitude_m = data.altitude_km * 1000.0
    data.r0 = EARTH_RADIUS + data.altitude_m
  
    # Initial state vector: [x, y, z, vx, vy, vz]
    data.initial_state = np.array([data.r0, 0.0, 0.0, 0.0, data.v0, 0.0])
    # initial position and velocity vectors
    data.r0_vec = np.array([data.r0, 0.0, 0.0])
    data.v0_vec = np.array([0.0, data.v0, 0.0])

    orbit_data(data)  # Calculates mission data
    simulate(data)   # Numerical integration based on mission data

    # ---------------------- 3D rendering and logging ----------------------------------------
    fig = plt.figure(figsize=(22, 10))
    fig.canvas.manager.set_window_title("Mission Control - Orbital Simulator")
    ax = fig.add_axes([0.18, 0.1, 0.55, 0.85], projection='3d') # defining the 3D plot area and the axis
    
    plot_3D_orbit(data, ax, fig)
    
    # initial logging
    data.man_num=0   # initial number for multiple maneuvers and logging.
    history = []
    history = maneuver_logs(history,data,fig)

    # ---------------------- Orbital maneuvers ---------------------------------
    # Defines new MissionData type object to store maneuver data
    maneuver_data = MissionData()

    # Create a list to hold the selected direction, allowing it to be modified within the nested function
    maneuver_type= {'direction': 'prograde', 'position': 'perigee'}  # Default direction and position
    # Create maneuver buttons to store button data and pass the selected_direction dictionary to allow updates
    control_buttons = maneuver_buttons(ax, fig, maneuver_type,data.escape,maneuver_data)
    
    # maneuver number for multiple maneuvers and logging.
    maneuver_data.man_num = 0

    #Inputs DeltaV values for orbital maneuvers, using MathPlotlib textbox
    ax_textbox = fig.add_axes([0.70, 0.30, 0.26, 0.05])
    fig.text(0.70, 0.39, "BURN Δv VALUES", fontsize=12, fontweight='bold', color='navy')
    text_box = TextBox(ax_textbox, "[m/s]: ", initial='1000.0')  

    def input_delta_v(event): #converts text from the textbox in actual float values
        if not cooldown_ready():
            return
        
        try:
            # Converts DeltaV string into float value
            maneuver_data.DeltaV = float(text_box.text.strip().replace(",", "."))  # Estrapolates content from textbox
            if maneuver_data.DeltaV <= 0: raise ValueError
            
            print(f" Delta-V defined as: {maneuver_data.DeltaV/1000} km/s ({maneuver_data.DeltaV} m/s)")
            
            # Runs the simulation and numerical integration for newly defined data
            print("--------------------------- RUNNING maneuver WITH SELECTED DATA --------------------------")
            if maneuver_run_simulation(maneuver_data,maneuver_type,data):
                print("Rendering Maneuver...")
                maneuver_3d_plot(ax,maneuver_data) # Plots the maneuver
                nonlocal history
                history = maneuver_logs(history,maneuver_data,fig) # Logs the maneuver
                if len(history) == 2 and not hasattr(fig, "log_buttons"):  #If not already, creates buttons to change maneuver on the first maneuver created
                    history = change_logs(history, fig)  
            else:
                print("Maneuver cancelled. Insert New maneuver")
        except ValueError:
            print("Error: DeltaV must be a real positive number")

    # Cooldown function to avoid spamming
    cooldown = 1.5
    last_action_time = 0.0
    def cooldown_ready():
        nonlocal last_action_time
        now = monotonic()
        if now - last_action_time < cooldown:
            print("Cooldown not ready")
            return False
        last_action_time = now
        return True
    
    # Calls input funciton upon submitting the value using a button
    ax_submit_btn = fig.add_axes([0.70, 0.22, 0.12, 0.04])
    submit_btn = Button(ax_submit_btn, "Submit Δv")
    submit_btn.on_clicked(input_delta_v)  
    
    ax.figure.canvas.draw()
    plt.show()

def simulate(d): 
    """ 
    Simulates using numerical integration in numpy library the orbit, storing the solution in a vector
    """
    # Mission data prints
    print(f"\n--- MISSION PARAMETERS ---")
    print(f"Altitude: {d.altitude_km} km")
    print(f"Initial Radius: {d.r0 / 1000.0:.2f} km")
    print(f"Initial Velocity: {d.v0:.2f} m/s ({d.v0 / 1000.0:.2f} km/s)")
    print(f"Orbital Eccentricity (e): {d.e:.4f}")
    print(f"Perigee Distance: {d.r_p / 1000.0:.2f} km (Alt: {(d.r_p - EARTH_RADIUS) / 1000.0:.2f} km)")
    if not d.escape:
        print(f"Apogee Distance: {d.r_a / 1000.0:.2f} km (Alt: {(d.r_a - EARTH_RADIUS) / 1000.0:.2f} km)")
    print(f"\n--- ESCAPE VELOCITY ANALYSIS ---")
    print(f"Escape Velocity at Starting Position: {d.v_esc_current / 1000.0:.2f} km/s ({d.v_esc_current} m/s)")
    print(f"Escape Velocity at Perigee:          {d.v_esc_perigee / 1000.0:.2f} km/s ({d.v_esc_perigee} m/s)")
    if not d.escape:
        print(f"Escape Velocity at Apogee:           {d.v_esc_apogee / 1000.0:.2f} km/s ({d.v_esc_apogee} m/s)")
        print(f"Calculated Orbital Period: {d.orbital_period / 60.0:.2f} minutes")

    # ------ Numerical Integration --------
    if not d.escape: 
        print(" --------------------- Starting Closed Orbit Simulation --------------------- ")
        # Define time span for the simulation (1 full orbital period) and evaluated time
        t_eval = np.linspace(0.0, d.orbital_period, 500)
        t_span = (0.0, d.orbital_period)

        # Run numerical integration
        print("\nRunning numerical integration (solve_ivp)...")
        d.solution = solve_ivp(
            fun=two_body_equations,
            t_span=t_span,
            y0=d.initial_state,
            t_eval=t_eval,
            rtol=1e-9,
            atol=1e-9
        )
    else:
      # For open orbits, open a Matplotlib popup for simulation duration [hours]
      print("\n --------------------- Starting Open Orbit Simulation --------------------- ")
      dur_popup = plt.figure(figsize=(6.2, 2.4))
      dur_popup.canvas.manager.set_window_title("Open Orbit Duration")

      dur_popup.text(
          0.05,
          0.78,
          "OPEN ORBIT DURATION",
          fontsize=11,
          fontweight="bold",
          color="navy",
      )

      ax_dur = dur_popup.add_axes([0.58, 0.42, 0.35, 0.18])
      tb_dur = TextBox(ax_dur, "Duration [hours]: ", initial="24.0")

      ax_dur_sub = dur_popup.add_axes([0.62, 0.10, 0.28, 0.20])
      btn_dur_sub = Button(ax_dur_sub, "Submit")

      is_submitted = False

      def submit_duration(event):
        nonlocal is_submitted
        try:
          hours_val = float(tb_dur.text.strip().replace(",", "."))
          if hours_val <= 0:
            print("Error: Duration must be greater than zero.")
            return
          d.simulation_duration = hours_val * 3600.0
          is_submitted = True
          print("Duration Selected")
          dur_popup.canvas.stop_event_loop()
          plt.close(dur_popup)
        except ValueError:
          print("Error: Please enter a valid numerical value.")

      def on_popup_close(event):
        dur_popup.canvas.stop_event_loop()
        print("Exiting open time popup...")

      btn_dur_sub.on_clicked(submit_duration)
      dur_popup.canvas.mpl_connect("close_event", on_popup_close)

      dur_popup.canvas.draw()
      plt.show(block=False)
      dur_popup.canvas.manager.window.attributes("-topmost", True)
      dur_popup.canvas.manager.window.attributes("-topmost", False)

      dur_popup.canvas.start_event_loop()

      if not is_submitted:
        print("Cancelling Maneuver...")
        return False

      t_span = (0.0, d.simulation_duration)
      t_eval = np.linspace(0.0, d.simulation_duration, 500)

      print("\nRunning numerical integration for open orbit (solve_ivp)...\n")
      d.solution = solve_ivp(
          fun=two_body_equations,
          t_span=t_span,
          y0=d.initial_state,
          t_eval=t_eval,
          rtol=1e-9,
          atol=1e-9,
      )
    

    # Calculate the distance traveled (in the selected timespan for open orbits, and in one period for closed orbits)
    d.distance_traveled = np.linalg.norm(np.diff(d.solution.y[0:3, :], axis=1), axis=0).sum() /1000.0  # Converted to kilometers

    print("\nSimulation completed successfully!")
    print(f"Final simulated position [x, y, z] (m): {d.solution.y[0:3, -1]}")
    return True        

def orbit_data(d: MissionData):
    """ Defines orbit mission data using mathematical formulas from Orbital Mechanics"""  
    
    # Checks for open orbits
    if d.v0**2 > 2.0 * MU_EARTH / d.r0:
        print("Warning: This is an open orbit (hyperbolic trajectory).")
        d.escape = True
    else:
        print("Closed orbit detected.")
        d.escape = False

    # Defining solution vectors
    # 1. Specific Angular Momentum vector
    d.h_vec = np.cross(d.r0_vec, d.v0_vec)
    d.h_unit = d.h_vec / np.linalg.norm(d.h_vec)
    d.h = np.linalg.norm(d.h_vec) 
    # 2. eccentricy vector
    d.e_vec = np.cross(d.v0_vec, d.h_vec) / MU_EARTH - (d.r0_vec / d.r0)
    d.e_unit = d.e_vec / np.linalg.norm(d.e_vec)

    # Defining solution scalars
    # 1. Eccentricity and specific orbital energy (epsilon)
    d.eps = (d.v0**2 / 2.0) - (MU_EARTH / d.r0)
    d.e = np.sqrt(1.0 + (2.0 * d.eps * (d.h**2)) / (MU_EARTH**2))

    # 2. Perigee distance, speed and vectors
    d.r_p = (d.h**2) / MU_EARTH / (1.0 + d.e)
    d.r_p_vec = (d.e_unit * d.r_p) / 1000.0  #km conversion for easier scale
    d.v_p = d.h / d.r_p
    d.v_p_vec = d.v_p * np.cross(d.h_vec / d.h, d.e_unit)
    
    # 3. local escape velocity
    d.v_esc_current = np.sqrt(2.0 * MU_EARTH / d.r0)
    d.v_esc_perigee = np.sqrt(2.0 * MU_EARTH / d.r_p)

    if not d.escape: #Closed orbit only parameters
        #Semi-major axis
        d.a = -MU_EARTH / (2.0 * d.eps)

        # Apogee distance, speed and vectors
        d.r_a = d.a * (1.0 + d.e)
        d.r_a_vec = (-d.e_unit * d.r_a) / 1000.0 
        d.v_a = d.h / d.r_a
        d.v_a_vec = d.v_a * np.cross(d.h_vec / d.h, -d.e_unit)
        # Apogee escape velocity
        d.v_esc_apogee = np.sqrt(2.0 * MU_EARTH / d.r_a)
        #orbital period (Kepler's third law)
        d.orbital_period = 2.0 * np.pi * np.sqrt((d.a**3) / MU_EARTH)
    else: #Empty values for open orbits (for further use)
        d.r_a_vec = None  
        d.a = None          
        d.orbital_period = None
        d.r_a = None
        d.v_esc_apogee = None
        d.r_a_vec = None  

    print("Data Calculation Complete")

def plot_3D_orbit(d: MissionData, ax, fig ): 
    """ Visualization of the orbit in 3D using Matplotlib """
    
    print("\nGenerating 3D Orbit Plot...")
    
    # Extract x, y, z positions from solution.y and convert meters to kilometers for readability
    x = d.solution.y[0] / 1000.0
    y = d.solution.y[1] / 1000.0
    z = d.solution.y[2] / 1000.0

    # Set limits for axes based on the maximum distance from the origin
    if not d.escape:
        max_distance = d.r_a / 1000.0
    else:
        max_distance = np.max(np.sqrt(x*x + y*y + z*z))/ 1000.0
    limit = max_distance * 1.2  # padding for better visualization
    ax.set_xlim([-limit, limit])
    ax.set_ylim([-limit, limit])
    ax.set_zlim([-limit, limit])
    ax.set_box_aspect([1, 1, 1])  # equal aspect ratio for axes

    # Plot the main orbital path
    lines = ax.plot(x, y, z, label='Original Satellite Trajectory', color='red', linewidth=2)
    
    # Plot the Earth at the origin (0, 0, 0) as a blue sphere
    ax.scatter([0], [0], [0], color='dodgerblue', s=200, label='Earth Center')

    # Earth's surface for visualization (sphere)
    u = np.linspace(0, 2 * np.pi, 10)
    v = np.linspace(0, np.pi, 10)
    X_earth = EARTH_RADIUS_km * np.outer(np.cos(u), np.sin(v))
    Y_earth = EARTH_RADIUS_km * np.outer(np.sin(u), np.sin(v))
    Z_earth = EARTH_RADIUS_km * np.outer(np.ones(np.size(u)), np.cos(v))
    ax.plot_surface(X_earth, Y_earth, Z_earth, color='green', alpha = 0.6)

    # Visualization of Perigee Vector
    ax.plot([0, d.r_p_vec[0]], [0, d.r_p_vec[1]], [0, d.r_p_vec[2]], 
            color='blue', linestyle='--', linewidth=1.5, alpha=0.7)
    ax.scatter([d.r_p_vec[0]], [d.r_p_vec[1]], [d.r_p_vec[2]], 
               color='blue', s=80, label='[1] Perigee')

     # Visualization of Apogee Vector (if the orbit is closed)
    if not d.escape:
        ax.plot([0, d.r_a_vec[0]], [0, d.r_a_vec[1]], [0, d.r_a_vec[2]], 
                color='cyan', linestyle='--', linewidth=1.5, alpha=0.7)
        ax.scatter([d.r_a_vec[0]], [d.r_a_vec[1]], [d.r_a_vec[2]], 
                   color='cyan', s=80, label='[2] Apogee')

    # Set labels and formatting
    ax.set_title(f"Orbital Trajectory (Altitude: {d.altitude_km} km, starting speed: {d.v0 / 1000.0:.2f} km/s)", fontsize=14)
    ax.set_xlabel("X Position [km]")
    ax.set_ylabel("Y Position [km]")
    ax.set_zlabel("Z Position [km]")
    ax.legend()

    # Display the interactive plot window

def maneuver_buttons(ax,fig,selected_direction,esc,d): 
    """ defines the interactive buttons for selecting burn position and direction, and updates their colors based on user selection """
    d.selected_direction = selected_direction
    
    # Updates the button colors to indicate the selected position and direction
    def update_button_colors():
        
        # Update button colors based on the selected position
        if d.selected_direction['position'] == 'perigee':
            btn_per.color = 'limegreen'
            btn_apo.color = 'lightgray'
        else:
            btn_per.color = 'lightgray'
            btn_apo.color = 'limegreen'

        # Update button colors based on the selected direction
        for btn, dir_label in zip([btn_prog, btn_ret, btn_rout, btn_rin, btn_norm, btn_anorm],
                                    ['prograde', 'retrograde', 'radial_out', 'radial_in', 'normal', 'anti_normal']):
            if d.selected_direction['direction'] == dir_label:
                btn.color = 'limegreen'
            else:
                btn.color = 'lightgray'

        fig.canvas.draw_idle()  # Redraw the figure to update button colors 
    
    # Set direction of the maneuver based on the clicks
    def set_direction(label):
        d.selected_direction['direction'] = label
        print(f">> Direction selected: {label.upper()}")

        # Update button colors when direction is changed
        update_button_colors() 

    # Set position of the maneuver (Perigee or Apogee)
    def set_position(pos):
        d.selected_direction['position'] = pos
        print(f">> Burn Position selected: {pos.upper()}")

        # Update button colors when position is changed
        update_button_colors()  

       
    

    # --- Button Placement  ---
    fig.text(0.70, 0.90, "maneuver MANAGEMENT", fontsize=12, fontweight='bold', color='navy')
    
    #  Burn Position: Perigee / Apogee ---
    fig.text(0.70, 0.84, "1. Burn Location:", fontsize=10, fontweight='bold')
    ax_per = fig.add_axes([0.70, 0.78, 0.12, 0.05])
    ax_apo = fig.add_axes([0.84, 0.78, 0.12, 0.05])
    btn_per = Button(ax_per, 'Perigee', color='limegreen', hovercolor='skyblue')
    if not esc:
        btn_apo = Button(ax_apo, 'Apogee', color='lightgray', hovercolor='skyblue')
    else:
        ax_apo.set_visible(False)

    btn_per.on_clicked(lambda event: set_position('perigee'))
    if not esc:
        btn_apo.on_clicked(lambda event: set_position('apogee'))

    # Burn Direction: Prograde / Retrograde / Radial Out / Radial In / Normal / Anti-Normal
    fig.text(0.70, 0.70, "2. Burn Direction:", fontsize=10, fontweight='bold')
    
    # 1. Prograde / Retrograde
    ax_prog = fig.add_axes([0.70, 0.64, 0.12, 0.05])
    ax_ret  = fig.add_axes([0.84, 0.64, 0.12, 0.05])
    btn_prog = Button(ax_prog, 'Prograde', color='limegreen', hovercolor='skyblue')
    btn_ret  = Button(ax_ret, 'Retrograde', color='lightgray', hovercolor='skyblue')

    btn_prog.on_clicked(lambda event: set_direction('prograde'))
    btn_ret.on_clicked(lambda event: set_direction('retrograde'))

    # 2. Radial Out / Radial In
    ax_rout = fig.add_axes([0.70, 0.58, 0.12, 0.05])
    ax_rin  = fig.add_axes([0.84, 0.58, 0.12, 0.05])
    btn_rout = Button(ax_rout, 'Radial Out', color='lightgray', hovercolor='skyblue')
    btn_rin  = Button(ax_rin, 'Radial In', color='lightgray', hovercolor='skyblue')

    btn_rout.on_clicked(lambda event: set_direction('radial_out'))
    btn_rin.on_clicked(lambda event: set_direction('radial_in'))

    # 3. Normal / Anti-Normal
    ax_norm  = fig.add_axes([0.70, 0.52, 0.12, 0.05])
    ax_anorm = fig.add_axes([0.84, 0.52, 0.12, 0.05])
    btn_norm  = Button(ax_norm, 'Normal', color='lightgray', hovercolor='skyblue')
    btn_anorm = Button(ax_anorm, 'Anti-Normal', color='lightgray', hovercolor='skyblue')

    btn_norm.on_clicked(lambda event: set_direction('normal'))
    btn_anorm.on_clicked(lambda event: set_direction('anti_normal'))

    fig.canvas.draw()
    plt.pause(0.001) 
    
    if not esc:
        return [btn_per, btn_apo, btn_prog, btn_ret, btn_rout, btn_rin, btn_norm, btn_anorm]
    else:
        return [btn_per, btn_prog, btn_ret, btn_rout, btn_rin, btn_norm, btn_anorm]

def maneuver_run_simulation(md, mt, cd):
    #Variable acronyms stands for maneuver data, maneuver type, current data
    
    # Conditional selection of position for numerical integration
    if mt['position'] == 'perigee':
        md.r_burn = cd.r_p_vec*1000 # reconversion to meters
        # Perigee loaded as selected maneuver position
        md.v_base = cd.v_p_vec 
    else:
        md.r_burn = cd.r_a_vec*1000
        # Apogee loaded as selected maneuver position
        md.v_base = cd.v_a_vec
    
    # Conditional selection of direction for numerical integration
    if mt['direction'] == 'prograde':
        #defining prograde versor, multiplying for deltaV and adding to base velocity
        md.v_burn = md.v_base + md.DeltaV*(md.v_base/np.linalg.norm(md.v_base) )
    elif mt['direction'] == 'retrograde':
        #defining retrograde versor, multiplying for deltaV and adding to base velocity
        md.v_burn = md.v_base - md.DeltaV*(md.v_base/np.linalg.norm(md.v_base) )
    elif mt['direction'] == 'radial_out':
        #defining radial versor, multiplying for deltaV and adding to base velocity
        md.v_burn = md.v_base + md.DeltaV*(md.r_burn / np.linalg.norm(md.r_burn))
    elif mt['direction'] == 'radial_in':
        #defining antiradial versor, multiplying for deltaV and adding to base velocity
        md.v_burn = md.v_base - md.DeltaV*(md.r_burn / np.linalg.norm(md.r_burn))
    elif mt['direction'] == 'normal':
        #defining normal versor, multiplying for deltaV and adding to base velocity
        md.v_burn = md.v_base + md.DeltaV*cd.h_unit
    else:
        #defining antinormal versor, multiplying for deltaV and adding to base velocity
        md.v_burn = md.v_base - md.DeltaV*cd.h_unit

    # Checkprints
    print("Starting calculation with current parameters:")
    print("New starting velocity: ", md.v_burn)
    print("New starting position: ", md.r_burn)
    print("DeltaV (in m/s): ", md.DeltaV)

    md.initial_state = np.array([
        md.r_burn[0], md.r_burn[1], md.r_burn[2],
        md.v_burn[0], md.v_burn[1] , md.v_burn[2]
        ])
    
    #defining variables for further calculations
    md.r0_vec = md.r_burn 
    md.v0_vec = md.v_burn
    md.r0 = np.linalg.norm(md.r_burn)
    md.v0 = np.linalg.norm(md.v_burn)
    
    print("Calculating New Orbit data...")
    orbit_data(md)
    md.altitude_m = np.linalg.norm(md.r0_vec - md.e_unit*EARTH_RADIUS)
    md.altitude_km = np.linalg.norm(md.altitude_m/1000)
    print("Simulating New Orbit...")
    if simulate(md):    
        print("Burn Calculation completed")
        return True
    else:
        return False

def maneuver_3d_plot(ax,d: MissionData ): 
    """ Plots additional maneuvers over the old ones and highlights burn position """
    d.man_num = d.man_num+1
    cmap = plt.get_cmap("Set2")
    d.man_color = cmap((d.man_num-1) % cmap.N)
    
    sc = ax.scatter([d.r_burn[0]/1000],[d.r_burn[1]/1000],[d.r_burn[2]/1000],
        color='gold', s=60, marker='*')    
        
    # uses the positions array to plot new coordinates
    lines = ax.plot(d.solution.y[0]/1000, d.solution.y[1]/1000, d.solution.y[2]/1000, 
            label=f"maneuver #{d.man_num}", color=d.man_color, linewidth=2.0) 
    
    d.artist = [sc] + list(lines)
        

    # Redraws Axes
    ax.legend()
    ax.figure.canvas.draw()
    
    print("3D rendering of new maneuver complete")

def maneuver_logs(hist , d: MissionData, fig):
    """ Stores the orbit data for the maneuver inside an interactible menu """
    
    def create_logs(fig,d):
        """ Create the logs where the maneuvers will be stored """
        initial_entry = {  #Dictionary to store the needed data, needed to reuse the maneuver_data variabile
        "man_num": 0,
        "title": "Initial Orbit",
        "escape": d.escape,
        "e": d.e,
        "h": d.h,
        "eps": d.eps,
        "r_p_km": d.r_p / 1000.0, # (Adjusted for km)
        "r_a_km": (d.r_a / 1000.0) if (not d.escape) else (None),  # (Adjusted for km) The value will be "None" if the orbit is open
        "v_p": d.v_p,
        "v_a": (d.v_a) if (not d.escape) else (None), # None for open orbits
        "period": (d.orbital_period/60) if (not d.escape) else (None),  # (Adjusted for minutes) The value will be "None" if the orbit is open
        "timespan": (d.simulation_duration/3600) if (d.escape) else (None), # (Adjusted for minutes) The value will be "None" if the orbit is closed
        "travdistance": d.distance_traveled,
        "escapes": d.v_esc_current,
        "escapep": d.v_esc_perigee,
        "escapea": (d.v_esc_apogee) if (not d.escape) else (None), # None for open orbits
        "DeltaV": 0.0,
        "position": None,
        "direction": None,
         }
        
        nonlocal hist
        hist.append(initial_entry) #Adds the Manouver Data to the logs
        
        # Creation of interface for logs
        fig.log_idx = 0
        fig.log_text = fig.text(
            0.015,
            0.86,
            "",
            fontsize=12.5,
            va="top",
            ha="left",
            family="monospace",
            linespacing = 1.35,
            bbox=dict(
                boxstyle="round,pad=0.7",
                facecolor="whitesmoke",
                edgecolor="#b0bec5",
            ),
        )
        
        return initial_entry
    
    def update_logs(fig,d):
        """ Updates the logs with new maneuver data """
        entry = {  #Dictionary to store the needed data, needed to reuse the maneuver_data variabile
        "man_num": d.man_num,
        "title": "Maneuver Orbit",
        "escape": d.escape,
        "e": d.e,
        "h": d.h,
        "eps": d.eps,
        "r_p_km": d.r_p / 1000.0, # (Adjusted for km)
        "r_a_km": (d.r_a / 1000.0) if (not d.escape) else (None),  # (Adjusted for km) The value will be "None" if the orbit is open
        "v_p": d.v_p,
        "v_a": (d.v_a) if (not d.escape) else (None), # None for open orbits
        "period": (d.orbital_period/60) if (not d.escape) else (None),  # (Adjusted for minutes) The value will be "None" if the orbit is open
        "timespan": (d.simulation_duration/3600) if (d.escape) else (None), # (Adjusted for hours) The value will be "None" if the orbit is closed
        "travdistance": d.distance_traveled,
        "escapes": d.v_esc_current,
        "escapep": d.v_esc_perigee,
        "escapea": (d.v_esc_apogee) if (not d.escape) else (None), # None for open orbits
        "DeltaV": d.DeltaV,
        "position": d.selected_direction['position'],
        "direction": d.selected_direction['direction'],
        "artist":  d.artist,  # For 3D plot management and highlighting 
        }
        
        nonlocal hist
        hist.append(entry)
        fig.log_idx = len(hist)-1

        fig.canvas.draw_idle()
        
        return entry
    
    if d.man_num == 0:
        show_logs(create_logs(fig,d),fig)
    else:
        show_logs(update_logs(fig,d),fig)
        
    return hist

def show_logs(active_entry,fig):
        print("Showing logs for maneuver number ",active_entry['man_num'] )
        fig.log_text.set_text(
                            f"""
[{active_entry['title']}] (#{active_entry['man_num']})
Orbit Type: {("Open") if active_entry['escape'] else ("Closed") }
{(f"\nMANEUVER INFO:\nBurn Direction: {active_entry['direction']}\nBurn Position: {active_entry['position']}\nDeltaV: {active_entry['DeltaV']}\n") if active_entry['man_num'] != 0 else ""}
GENERAL ORBIT DATA: 
Eccentricty: {active_entry['e']:.4f} 
Specific Angular Momentum: {active_entry['h']:.2f} m^2/s 
Specific Orbital Energy: {active_entry['eps']:.2f} j/kg

PERIGEE {("AND APOGEE") if not active_entry['escape'] else ""} DATA: 
P distance from earth's center: {active_entry['r_p_km']:.2f} km 
P velocity {active_entry['v_p']:.2f} m/s 
{(f"A distance from earth's center {active_entry['r_a_km']:.2f} km\nA velocity {active_entry['v_a']:.2f} m/s\n")if not active_entry['escape'] else ""}
P escape velocity: {active_entry['escapep']:.2f} m/s
{f"A escape velocity: {active_entry['escapea']:.2f} m/s" if not active_entry['escape'] else ""}
starting escape velocity: {active_entry['escapes']:.2f} m/s

{(f"PERIOD: {active_entry['period']:.2f} h\n")if not active_entry['escape'] else (f"TIMESPAN: { active_entry['timespan']:.2f} h")} 
Distance travelled in said time: {active_entry['travdistance']:.2f} km

                """ 
                )
        fig.canvas.draw_idle()
    
def change_logs(hist,fig): 
    """ Changes the shown data in the logs and deletes unwanted maneuvers """
    
    # Cooldown function to avoid spamming
    cooldown = 0.3
    last_action_time = 0.0
    def cooldown_ready():
        nonlocal last_action_time
        now = monotonic()
        if now - last_action_time < cooldown:
            print("Cooldown not ready")
            return False
        last_action_time = now
        return True
        
    # Create Buttons for changing log pages
    def next_log(event):
        if not cooldown_ready():
            return
        nonlocal hist
        if fig.log_idx < len(hist)-1:
            fig.log_idx += 1
            print("Changing page to maneuver log n° ",fig.log_idx)
            show_logs(hist[fig.log_idx],fig)
            hide_delete_log()
        else:
            print("Error: Maximum page reached")
            hide_delete_log()
            return False    
    
    def prev_log(event):
        if not cooldown_ready():
            return
        nonlocal hist
        if fig.log_idx > 0:
            fig.log_idx -= 1
            print("Changing page to maneuver log n° ",fig.log_idx)
            hide_delete_log()
            show_logs(hist[fig.log_idx],fig)
        else:
            print("Error: Minimum page reached")
            hide_delete_log()
            return False
           
    ax_prev = fig.add_axes([0.015, 0.88, 0.065, 0.035])
    ax_next = fig.add_axes([0.085, 0.88, 0.065, 0.035])
    btn_prev = Button(ax_prev, "Prev")
    btn_next = Button(ax_next, "Next")
    btn_prev.on_clicked(prev_log)
    btn_next.on_clicked(next_log)        
    
         
    # Create Buttons for deleting maneuver
    
    def delete_log(event):
        if not cooldown_ready():
            return
        if fig.log_idx == 0:  #Redundant check for avoiding the deletion of main orbit
            return
        
        nonlocal hist
        smallhist = hist.pop(fig.log_idx)
        
        # Deletes the plotted orbit
        for i in smallhist.get("artist",[]):
            i.remove()
        
        if fig.log_idx >= len(hist): # Exception for last element 
            fig.log_idx = len(hist)-1 # moves the index one behind if the element is the last
            print("Last element Exception: moving index one behind")
        
        print("Maneuver deleted..")
        show_logs(hist[fig.log_idx],fig)
        
        hide_delete_log()
        
        fig.axes[0].legend()  #Updates the legend on the first ax created
        fig.canvas.draw_idle()
        
    def hide_delete_log():
        if fig.log_idx != 0:
            ax_del.set_visible(True)
        else:
            ax_del.set_visible(False)
    

        
        
    
    ax_del = fig.add_axes([0.015, 0.925, 0.135, 0.035])
    
    btn_del = Button(ax_del, "Delete")
    btn_del.on_clicked(delete_log)
    
    hide_delete_log()
    
    # Button reference
    fig.log_buttons = [btn_prev, btn_next, btn_del]
    
    
    fig.canvas.draw_idle()          
    return hist     
    
if __name__ == "__main__":
    run_interactive_simulation()
    
