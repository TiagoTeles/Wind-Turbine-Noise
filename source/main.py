"""
Author:   T. Moreira da Fonte Fonseca Teles
Email:    tmoreiradafont@tudelft.nl
Date:     2026-12-09
License:  GNU GPL 3.0
"""

import os

import numpy as np

from source.acoustics.frequency import one_third_octave, source_frequency
from source.acoustics.leading_edge_noise import leading_edge_noise
from source.acoustics.trailing_edge_noise import trailing_edge_noise
from source.atmosphere.absorption import attenuation_coefficient, molar_concentration
from source.atmosphere.isa import density, kinematic_viscosity, speed_of_sound
from source.atmosphere.turbulence import surface_roughness_length, turbulence_intensity, turbulence_length_scale
from source.boundary_layer.properties import boundary_layer_properties
from source.coordinates.retarded_coordinates import retarded_coordinates
from source.qblade.qblade import QBlade
from source.qblade.simulation import Simulation
from source.settings import *


# Run the QBlade simulation
print("Running the QBlade simulation...")

if not os.path.exists(QBLADE_RESULTS_PATH):

    # Create the results directory
    results_directory = os.path.dirname(QBLADE_RESULTS_PATH)
    results_name = os.path.splitext(os.path.basename(QBLADE_RESULTS_PATH))[0]
    os.makedirs(results_directory, exist_ok=True)

    # Initialise the simulation
    qblade = QBlade(QBLADE_SO_PATH)
    qblade.create_instance(QBLADE_OPENCL_DEVICE, QBLADE_OPENCL_GROUP_SIZE)
    qblade.load_sim_definition(QBLADE_SIMULATION_PATH)
    qblade.initialise_simulation()

    # Run the simulation
    qblade.run_full_simulation()
    qblade.export_results(0, results_directory, results_name, "")

    # Close the simulation
    qblade.close_instance()

# Run the aeroacoustic simulation
print("Running the aeroacoustic simulation...")

if not os.path.exists(AEROACOUSTIC_RESULTS_PATH):

    # Create the results directory
    results_directory = os.path.dirname(AEROACOUSTIC_RESULTS_PATH)
    os.makedirs(results_directory, exist_ok=True)

    # Read the simulation data
    simulation = Simulation(QBLADE_SIMULATION_PATH)
    turbine = simulation.turbine
    blade = turbine.blade

    # Read the simulation results
    simulation.read_results(QBLADE_RESULTS_PATH)

    # Determine the one-third octave frequencies
    f_o, _, _ = one_third_octave(F_MIN, F_MAX, BASE_10)

    # Determine the atmospheric conditions
    rho_0 = density(P_0, T_0)
    nu_0 = kinematic_viscosity(T_0, rho_0)
    c_0 = speed_of_sound(T_0)

    # Determine the attenuation coefficient
    h_0 = molar_concentration(P_0, T_0, H_R)
    alpha_0 = attenuation_coefficient(f_o, P_0, T_0, h_0)

    # Determine the rotor blade discretisation
    r, b, c = blade.discretise(ASPECT_RATIO, RADIUS_CUTOFF)

    # Determine the relative blade thicknesses
    t_01 = blade.get_geometry("thickness_01", r)
    t_10 = blade.get_geometry("thickness_10", r)

    # Determine the azimuthal and radial discretisations
    psi = np.linspace(0.0, 2 * np.pi, N_AZIMUTH, endpoint=False)
    R, PSI = np.meshgrid(r, psi)

    # Determine the azimuthally-averaged distributions
    U = np.mean(blade.get_results("velocity", PSI, R), axis=0)
    alpha = np.mean(blade.get_results("angle_of_attack", PSI, R), axis=0)

    # Determine the boundary layer properties
    properties = boundary_layer_properties(blade, c, r, U, alpha, nu_0, XFOIL_EXE_PATH, \
                                           XFOIL_ITERATION_LIMIT, XFOIL_TRANSITION_UPPER, \
                                           XFOIL_TRANSITION_LOWER, XFOIL_AMPLIFICATION, \
                                           XFOIL_PROBE_UPPER, XFOIL_PROBE_LOWER)

    U_e_upper, U_e_lower, delta_star_upper, delta_star_lower = properties

    # Determine the number of observers
    N_OBSERVER = N_THETA_OBSERVER * N_R_OBSERVER * N_Z_OBSERVER

    # Determine the observer coordinates in cylindrical coordinates
    theta_o = np.linspace(MIN_THETA_OBSERVER, MAX_THETA_OBSERVER, N_THETA_OBSERVER, endpoint=False)
    r_o = np.linspace(MIN_R_OBSERVER, MAX_R_OBSERVER, N_R_OBSERVER)
    z_o = np.linspace(MIN_Z_OBSERVER, MAX_Z_OBSERVER, N_Z_OBSERVER)

    theta_o_grid, r_o_grid, z_o_grid = np.meshgrid(theta_o, r_o, z_o, indexing="ij")

    # Convert cylindrical coordinates to Cartesian coordinates
    x_o_grid = r_o_grid * np.cos(theta_o_grid)
    y_o_grid = r_o_grid * np.sin(theta_o_grid)

    x_o_t = np.array([[x_o_grid.ravel()],
                      [y_o_grid.ravel()],
                      [z_o_grid.ravel()]])

    # Initialise the SPL arrays
    spl_le = np.empty((N_AZIMUTH, len(f_o), len(r), N_OBSERVER))
    spl_te = np.empty((N_AZIMUTH, len(f_o), len(r), N_OBSERVER))

    # Iterate over the azimuth angles
    for i in range(N_AZIMUTH):

        # Determine the azimuth angle
        psi = 2.0 * np.pi * i / N_AZIMUTH

        # Determine the retarded coordinates
        x_s_t, x_o_f = retarded_coordinates(turbine, psi, r, x_o_t, c_0)

        # Determine the source frequency
        f_s = source_frequency(simulation, psi, f_o, x_s_t, x_o_t, c_0)

        # Determine the turbine operating conditions
        u_hub = simulation.get_results("inflow_velocity", psi)
        z_hub = turbine.tower_height

        # Determine the turbulence characteristics
        z_0 = surface_roughness_length(u_hub, z_hub, nu_0)
        I = turbulence_intensity(x_s_t[2, :, :], z_0)
        L = turbulence_length_scale(x_s_t[2, :, :], z_0)

        # Scale the turbulence intensity
        I *= u_hub / U[:, np.newaxis]

        # Determine the observer coordinates
        x = x_o_f[0, :, :]
        y = x_o_f[1, :, :]
        z = x_o_f[2, :, :]

        # Determine the LE noise SPL
        spl_le[i, :, :, :] = leading_edge_noise(f_s, b, c, I, L, t_01, t_10, U, alpha, x, y, z, c_0, rho_0)

        # Determine the TE noise SPL
        spl_te_upper, Phi_pp_upper = trailing_edge_noise(f_s, b, c, U, U_e_upper, delta_star_upper, x, y, z, c_0, rho_0)
        spl_te_lower, Phi_pp_lower = trailing_edge_noise(f_s, b, c, U, U_e_lower, delta_star_lower, x, y, z, c_0, rho_0)
        spl_te[i, :, :, :] = 10.0 * np.log10(np.pow(10.0, spl_te_upper / 10.0) + np.pow(10.0, spl_te_lower / 10.0))

        # Determine the atmospheric absorbtion
        distance = np.linalg.norm(x_o_t - x_s_t, axis=0)[np.newaxis, :, :]
        attenuation = alpha_0[:, np.newaxis, np.newaxis] * distance
        spl_le[i, :, :, :] -= attenuation
        spl_te[i, :, :, :] -= attenuation

    # Save the results
    azimuth = np.linspace(0.0, 2*np.pi, N_AZIMUTH, endpoint=False)
    Phi_pp_upper = Phi_pp_upper[:, :, 0]
    Phi_pp_lower = Phi_pp_lower[:, :, 0]

    np.savez(AEROACOUSTIC_RESULTS_PATH, azimuth = azimuth, delta_star_lower = delta_star_lower, \
             delta_star_upper = delta_star_upper, frequency = f_o, radius = r, spl_le = spl_le, \
             spl_te = spl_te, x_o = x_o_t, Phi_pp_lower = Phi_pp_lower, Phi_pp_upper = Phi_pp_upper)
