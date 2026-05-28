"""
Author:   T. Moreira da Fonte Fonseca Teles
Email:    tmoreiradafont@tudelft.nl
Date:     2026-05-05
License:  GNU GPL 3.0

Store the blade data.

Classes:
    Blade

Functions:
    None

Exceptions:
    None
"""

import os
import sys

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import scipy as sp

from source.qblade.polar import Polar
from source.settings import QBLADE_SIMULATION_PATH, ASPECT_RATIO


class Blade():
    """
    A class to store the blade data.

    Methods:
        __init__ -- initialise the Blade class
        get_geometry -- get the blade geometry
        discretise -- discretise the blade
        read_results -- read the simulation results
        get_results -- get the simulation results

    Attributes:
        path : str -- path to the .bld file
        radius : np.ndarray -- radius, [m]
        chord : np.ndarray -- chord, [m]
        twist : np.ndarray -- twist angle, [rad]
        offset_y : np.ndarray -- offset in the y-direction, [m]
        offset_x : np.ndarray -- offset in the x-direction, [m]
        pitch_axis_y : np.ndarray -- pitch axis position the in y-direction, [-]
        pitch_axis_x : np.ndarray -- pitch axis position the in x-direction, [-]
        polar : np.ndarray -- polar object
        thickness_01 : np.ndarray -- airfoil thickness at x/c = 0.01 [-], [-]
        thickness_10 : np.ndarray -- airfoil thickness at x/c = 0.10 [-], [-]
        azimuth : np.ndarray -- azimuth angle, [rad]
        angle_of_attack : np.ndarray -- angle of attack, [rad]
        panel_radius : np.ndarray -- panel radius, [m]
        axial_force : np.ndarray -- axial force per unit span, [N/m]
        tangential_force : np.ndarray -- tangential force per unit span, [N/m]
        velocity : np.ndarray -- velocity, [m/s]
        beam_radius : np.ndarray -- beam radius, [m]
        axial_deflection : np.ndarray -- axial deflection, [m]
        radial_twist : np.ndarray -- radial twist angle, [rad]
    """

    def __init__(self, path):
        """
        Initialise the Blade class.

        Parameters:
            path : str -- path to the .bld file

        Returns:
            None
        """

        self.path = path

        # Read the blade geometry
        geometry = pd.read_csv(self.path, delimiter=r"\s+", names=["radius", "chord", "twist", \
                               "offset_y", "offset_x", "pitch_axis_y", "pitch_axis_x", "polar_path"], skiprows=16)

        # Add the blade geometry
        self.radius = geometry["radius"].to_numpy()
        self.chord = geometry["chord"].to_numpy()
        self.twist = geometry["twist"].to_numpy()
        self.offset_y = geometry["offset_y"].to_numpy()
        self.offset_x = geometry["offset_x"].to_numpy()
        self.pitch_axis_y = geometry["pitch_axis_y"].to_numpy()
        self.pitch_axis_x = geometry["pitch_axis_x"].to_numpy()

        # Convert the twist from [deg] to [rad]
        self.twist = np.radians(self.twist)

        # Add the Polar object
        self.polar = np.empty(self.radius.shape, dtype=Polar)

        for i in range(len(self.radius)):

            # Determine the Polar path
            polar_directory = os.path.dirname(self.path)
            polar_name = geometry["polar_path"].iat[i]
            polar_path = os.path.normpath(os.path.join(polar_directory, polar_name))

            # Add the Polar object
            self.polar[i] = Polar(polar_path)

        # Add the airfoil thicknesses
        self.thickness_01 = np.empty(self.radius.shape)
        self.thickness_10 = np.empty(self.radius.shape)

        for i in range(len(self.radius)):
            self.thickness_01[i] = self.polar[i].airfoil.thickness(0.01)
            self.thickness_10[i] = self.polar[i].airfoil.thickness(0.10)

        # Initialise the results attributes
        self.azimuth = None
        self.angle_of_attack = None
        self.panel_radius = None
        self.axial_force = None
        self.tangential_force = None
        self.velocity = None
        self.beam_radius = None
        self.axial_deflection = None
        self.radial_twist = None

    def get_geometry(self, key, radius):
        """
        Get the blade geometry.

        Parameters:
            key : str -- member name
            radius : np.ndarray -- radius, [m]

        Returns:
            value : np.ndarray -- property value
        """

        # Interpolate the geometry
        value = np.interp(radius, self.radius, getattr(self, key))

        return value

    def discretise(self, AR, cutoff):
        """
        Discretise the blade.

        Parameters:
            AR : float -- aspect ratio, [-]
            cutoff : float -- radial cutoff, [-]

        Returns:
            radius_p : np.ndarray -- panel radius, [m]
            span_p : np.ndarray -- panel span, [m]
            chord_p : np.ndarray -- panel chord, [m]
        """

        # Initialise the radius and chord lists
        radius = []
        chord = []

        # Limit the minimum cutoff
        cutoff = np.maximum(cutoff, self.radius[0] / self.radius[-1])

        # Start at the rotor blade tip
        radius.append(self.radius[-1])
        chord.append(self.chord[-1])

        # Loop until the cutoff is reached
        while radius[-1] > cutoff * self.radius[-1]:

            # Assume an initial guess
            c_panel = chord[-1]
            AR_panel = 0.0

            # Loop until the AR is reached
            while np.abs(AR_panel - AR) > 1.0E-3:

                # Determine the radius and chord
                r_new = radius[-1] - AR * c_panel
                c_new = self.get_geometry("chord", r_new)

                # Determine the aspect ratio
                b_panel = radius[-1] - r_new
                c_panel = (chord[-1] + c_new) / 2.0
                AR_panel = b_panel / c_panel

            # Save the new radius and chord
            radius.append(r_new)
            chord.append(c_new)

        # Replace with the blade root
        if radius[-1] < self.radius[0]:
            radius[-1] = self.radius[0]
            chord[-1] = self.chord[0]

        # Invert the radius and chord lists
        radius = np.array(radius[::-1])
        chord = np.array(chord[::-1])

        # Determine the panel radius and chord
        radius_p = (radius[1:] + radius[:-1]) / 2.0
        chord_p = (chord[1:] + chord[:-1]) / 2.0

        # Determine the panel span
        span_p = np.diff(radius)

        return radius_p, span_p, chord_p

    def read_results(self, results):
        """
        Read the simulation results.

        Parameters:
            results : pd.DataFrame -- simulation results

        Returns:
            None
        """

        # Determine the number of timesteps
        n_timesteps = len(results["Time~[s]"])

        # Determine the number of panels and beams
        n_panels = 0
        n_beams = 0

        for column in results.columns.values:
            if "Radius~BLD_1~PAN_" in column:
                n_panels += 1

            if "X_l~For.~BLD_1~pos~" in column:
                n_beams += 1

        # Read the panel radius
        self.panel_radius = np.empty(n_panels)

        for i in range(n_panels):
            self.panel_radius[i] = results[f"Radius~BLD_1~PAN_{i}~[m]"].iat[0]

        # Determine the beam radius
        self.beam_radius = np.linspace(self.radius[0], self.radius[-1], n_beams)

        # Read the azimuth angle
        self.azimuth = results["Azimuthal~Angle~BLD_1~[deg]"].to_numpy()

        # Read the aerodynamic blade distributions
        self.angle_of_attack = np.empty((n_timesteps, n_panels))
        self.axial_force = np.empty((n_timesteps, n_panels))
        self.tangential_force = np.empty((n_timesteps, n_panels))
        self.velocity = np.empty((n_timesteps, n_panels))

        for i in range(n_panels):
            self.angle_of_attack[:, i] = results[f"Angle~of~Attack~at~0.25c~BLD_1~PAN_{i}~[deg]"]
            self.axial_force[:, i] = results[f"Normal~Force~BLD_1~PAN_{i}~[N/m]"]
            self.tangential_force[:, i] = results[f"Tangential~Force~BLD_1~PAN_{i}~[N/m]"]
            self.velocity[:, i] = results[f"Total~Velocity~BLD_1~PAN_{i}~[m/s]"]

        # Read the structural blade distributions
        self.axial_deflection = np.empty((n_timesteps, n_beams))
        self.radial_twist = np.empty((n_timesteps, n_beams))

        for i in range(n_beams):
            self.axial_deflection[:, i] = results[f"X_b~Trl.Def.~BLD_1~pos~{(i / (n_beams - 1)):.3f}~[m]"]
            self.radial_twist[:, i] = results[f"Z_b~Rot.Def.~BLD_1~pos~{(i / (n_beams - 1)):.3f}~[deg]"]

        # Convert the angles from [deg] to [rad]
        self.azimuth = np.radians(self.azimuth)
        self.angle_of_attack = np.radians(self.angle_of_attack)
        self.radial_twist = np.radians(self.radial_twist)

    def get_results(self, key, azimuth, radius):
        """
        Get the simulation results.

        Parameters:
            key : str -- member key
            azimuth : np.ndarray -- azimuth angle, [rad]
            radius : np.ndarray -- radius, [m]
        Returns:
            value : np.ndarray -- property value
        """
    
        # Clamp the azimuth angle
        azimuth = azimuth % (2 * np.pi)

        # Check if the key is valid
        if key in ["angle_of_attack", "axial_force", "tangential_force", "velocity"]:

            # Create a 2D interpolator
            interpolator = sp.interpolate.RegularGridInterpolator((self.azimuth, self.panel_radius), \
                           getattr(self, key), bounds_error=False, fill_value=None)

        elif key in ["axial_deflection", "radial_twist"]:

            # Create a 2D interpolator
            interpolator = sp.interpolate.RegularGridInterpolator((self.azimuth, self.beam_radius), \
                           getattr(self, key), bounds_error=False, fill_value=None)

        else:
            print("Invalid key!")
            sys.exit(1)

        # Interpolate the results
        value = interpolator((azimuth, radius))

        return value

if __name__ == "__main__":

    # Import the Simulation class
    from source.qblade.simulation import Simulation

    # Create the Blade object
    simulation = Simulation(QBLADE_SIMULATION_PATH)
    turbine = simulation.turbine
    blade = turbine.blade

    # Discretise the blade
    radius, span, chord = blade.discretise(ASPECT_RATIO, 0.0)

    # Show the blade discretisation
    plt.bar(radius, chord, width=span, color="tab:blue", edgecolor="black", label="Discretised", zorder=2)
    plt.plot(blade.radius, blade.chord, color="tab:orange", label="Continuous", zorder=3)
    plt.xlabel("Radius, [m]")
    plt.ylabel("Chord, [m]")
    plt.xlim(blade.radius[0], blade.radius[-1])
    plt.ylim(0.0, 8.0)
    plt.legend()
    plt.grid(zorder=0)
    plt.show()

    # Determine the number of panels for different ARs
    aspect_ratios = []
    n_panels = []

    for aspect_ratio in np.linspace(1.0, 10.0, 1000):

        # Discretise the blade
        radius, span, chord = blade.discretise(aspect_ratio, 0.0)

        # Save the AR and number of panels
        aspect_ratios.append(aspect_ratio)
        n_panels.append(len(radius))

    # Show the number of panels
    plt.plot(aspect_ratios, n_panels)
    plt.xlabel("Aspect Ratio, [-]")
    plt.ylabel("Number of Panels, [-]")
    plt.xlim(1.0, 10.0)
    plt.ylim(0.0, 40.0)
    plt.grid()
    plt.show()
