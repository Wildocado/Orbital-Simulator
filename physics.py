"""
Core physics engine for orbital mechanics calculations.
Implements energy equations, state vectors, and equations of motion.
"""

import math
import numpy as np
from constants import MU_EARTH

def two_body_equations(t: float, state: np.ndarray) -> np.ndarray:
    """
    Computes the derivatives of the state vector (position and velocity)
    for a satellite under Earth's central gravitational field.
    
    :param t: Time (seconds) - required by ODE solvers
    :param state: A 6-element NumPy array [x, y, z, vx, vy, vz] in meters and m/s
    :return: A 6-element NumPy array of derivatives [vx, vy, vz, ax, ay, az]
    """
    # Extract position [x, y, z] and velocity [vx, vy, vz] from the 6-element state vector
    r_vec = state[0:3]
    v_vec = state[3:6]
    
    # Calculate the scalar distance (magnitude of r_vec)
    r_mag = np.linalg.norm(r_vec)
    
    # Compute acceleration vector using Newton's law of universal gravitation: a = - (mu / r^3) * r
    a_vec = -MU_EARTH / (r_mag**3) * r_vec
    
    # The derivative of position is velocity; the derivative of velocity is acceleration
    derivatives = np.concatenate((v_vec, a_vec))
    
    return derivatives