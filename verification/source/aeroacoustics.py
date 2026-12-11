"""
Author:   T. Moreira da Fonte Fonseca Teles
Email:    tmoreiradafont@tudelft.nl
Date:     2026-05-05
License:  GNU GPL 3.0
"""

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import scipy as sp

from source.acoustics.frequency import a_weighting
from source.qblade.simulation import Simulation
from source.settings import QBLADE_SIMULATION_PATH, AEROACOUSTIC_RESULTS_PATH, F_MAX, F_MIN
from verification.source.settings import CAA_SPL_SPECTRUM_3DS_PATH, CAA_SPL_SPECTRUM_DLR_PATH
from verification.source.settings import CAA_SPL_SPECTRUM_DTU_PATH, CAA_SPL_SPECTRUM_IAG_PATH
from verification.source.settings import CAA_SPL_SPECTRUM_NREL_PATH, CAA_SPL_SPECTRUM_TNO_PATH
from verification.source.settings import CAA_SPL_DIRECTIVITY_DLR_PATH, CAA_SPL_DIRECTIVITY_DTU_PATH
from verification.source.settings import CAA_SPL_DIRECTIVITY_IAG_PATH, CAA_SPL_DIRECTIVITY_TNO_PATH
from verification.source.settings import CAA_THICKNESS_3DS_PATH, CAA_THICKNESS_DLR_PATH
from verification.source.settings import CAA_THICKNESS_DTU_PATH, CAA_THICKNESS_IAG_PATH
from verification.source.settings import CAA_THICKNESS_TNO_PATH, CAA_WALL_SPECTRUM_3DS_PATH
from verification.source.settings import CAA_WALL_SPECTRUM_DTU_PATH, CAA_WALL_SPECTRUM_IAG_PATH


# Read the QBlade simulation
simulation = Simulation(QBLADE_SIMULATION_PATH)
turbine = simulation.turbine

# Read the simulation results
data = np.load(AEROACOUSTIC_RESULTS_PATH)

# Read the verification data
spl_spectrum_3ds = pd.read_csv(CAA_SPL_SPECTRUM_3DS_PATH)
spl_spectrum_dlr = pd.read_csv(CAA_SPL_SPECTRUM_DLR_PATH)
spl_spectrum_dtu = pd.read_csv(CAA_SPL_SPECTRUM_DTU_PATH)
spl_spectrum_iag = pd.read_csv(CAA_SPL_SPECTRUM_IAG_PATH)
spl_spectrum_nrel = pd.read_csv(CAA_SPL_SPECTRUM_NREL_PATH)
spl_spectrum_tno = pd.read_csv(CAA_SPL_SPECTRUM_TNO_PATH)

spl_directivity_dlr = pd.read_csv(CAA_SPL_DIRECTIVITY_DLR_PATH)
spl_directivity_dtu = pd.read_csv(CAA_SPL_DIRECTIVITY_DTU_PATH)
spl_directivity_iag = pd.read_csv(CAA_SPL_DIRECTIVITY_IAG_PATH)
spl_directivity_tno = pd.read_csv(CAA_SPL_DIRECTIVITY_TNO_PATH)

displacement_thickness_3ds = pd.read_csv(CAA_THICKNESS_3DS_PATH)
displacement_thickness_dlr = pd.read_csv(CAA_THICKNESS_DLR_PATH)
displacement_thickness_dtu = pd.read_csv(CAA_THICKNESS_DTU_PATH)
displacement_thickness_iag = pd.read_csv(CAA_THICKNESS_IAG_PATH)
displacement_thickness_tno = pd.read_csv(CAA_THICKNESS_TNO_PATH)

wall_pressure_spectrum_3ds = pd.read_csv(CAA_WALL_SPECTRUM_3DS_PATH)
wall_pressure_spectrum_dtu = pd.read_csv(CAA_WALL_SPECTRUM_DTU_PATH)
wall_pressure_spectrum_iag = pd.read_csv(CAA_WALL_SPECTRUM_IAG_PATH)

# Extract the data
azimuth = data["azimuth"]
delta_star_lower = data["delta_star_lower"]
delta_star_upper = data["delta_star_upper"]
frequency = data["frequency"]
radius = data["radius"]
spl_le = data["spl_le"]
spl_te = data["spl_te"]
x_o = data["x_o"]
Phi_pp_lower = data["Phi_pp_lower"]
Phi_pp_upper = data["Phi_pp_upper"]

# Determine the observer azimuths
theta = np.arctan2(x_o[1, 0, :], x_o[0, 0, :])

# Determine the blade SPLs
spl_le_blade = 10.0 * np.log10(np.sum(np.pow(10.0, spl_le / 10.0), axis=2))
spl_te_blade = 10.0 * np.log10(np.sum(np.pow(10.0, spl_te / 10.0), axis=2))

# Determine the rotor SPLs
spl_le_rotor = spl_le_blade + 10.0 * np.log10(turbine.n_blades)
spl_te_rotor = spl_te_blade + 10.0 * np.log10(turbine.n_blades)

# Determine the azimuthally averaged SPLs
spl_le_turbine = 10.0 * np.log10(np.mean(np.pow(10.0, spl_le_rotor / 10.0), axis=0))
spl_te_turbine = 10.0 * np.log10(np.mean(np.pow(10.0, spl_te_rotor / 10.0), axis=0))

# Determine the A-weighted SPLs
a_weights = a_weighting(frequency)[:, np.newaxis]
aspl_le_turbine = spl_le_turbine + a_weights
aspl_te_turbine = spl_te_turbine + a_weights

# Determine the overall A-weighted SPLs
oaspl_le_turbine = 10.0 * np.log10(np.sum(np.pow(10.0, aspl_le_turbine / 10.0), axis=0))
oaspl_te_turbine = 10.0 * np.log10(np.sum(np.pow(10.0, aspl_te_turbine / 10.0), axis=0))

# Wrap the overall A-weighted SPLs
theta_wrap = np.append(theta, theta[0])
oaspl_le_turbine_wrap = np.append(oaspl_le_turbine, oaspl_le_turbine[0])
oaspl_te_turbine_wrap = np.append(oaspl_te_turbine, oaspl_te_turbine[0])

# Determine the wall pressure spectrum at r = 37 [m]
interpolator_lower = sp.interpolate.RegularGridInterpolator((frequency, radius), Phi_pp_lower)
interpolator_upper = sp.interpolate.RegularGridInterpolator((frequency, radius), Phi_pp_upper)

Phi_pp_lower = interpolator_lower((frequency, 37.0 * np.ones(frequency.shape)))
Phi_pp_upper = interpolator_upper((frequency, 37.0 * np.ones(frequency.shape)))

# Create the azimuth labels
LABELS = {
    0: "0°\nDownstream",
    90: "90°\nLeft",
    180: "180°\nUpstream",
    270: "270°\nRight",
}

azimuths = np.arange(0, 360, 30)
labels = []

for azimuth in azimuths:
    labels.append(LABELS.get(azimuth, rf"${azimuth}°$"))

# Plot the inflow turbulence noise spectra
plt.semilogx(frequency, spl_le_turbine[:, 0], label="Thesis", zorder=2.1)
plt.semilogx(spl_spectrum_3ds["frequency"], spl_spectrum_3ds["spl_le"], ls="--", label="3DS")
plt.semilogx(spl_spectrum_dlr["frequency"], spl_spectrum_dlr["spl_le"], ls="--", label="DLR")
plt.semilogx(spl_spectrum_dtu["frequency"], spl_spectrum_dtu["spl_le"], ls="--", label="DTU")
plt.semilogx(spl_spectrum_iag["frequency"], spl_spectrum_iag["spl_le"], ls="--", label="IAG")
plt.semilogx(spl_spectrum_nrel["frequency"], spl_spectrum_nrel["spl_le"], ls="--", label="NREL")
plt.semilogx(spl_spectrum_tno["frequency"], spl_spectrum_tno["spl_le"], ls="--", label="TNO")
plt.xlabel("Frequency, [Hz]")
plt.ylabel("SPL, [dB]")
plt.xlim(F_MIN, F_MAX)
plt.ylim(15.0, 55.0)
plt.grid(which="both")
plt.legend()
plt.show()

# Plot the TBLTE noise spectra
plt.semilogx(frequency, spl_te_turbine[:, 0], label="Thesis", zorder=2.1)
plt.semilogx(spl_spectrum_3ds["frequency"], spl_spectrum_3ds["spl_te"], ls="--", label="3DS")
plt.semilogx(spl_spectrum_dlr["frequency"], spl_spectrum_dlr["spl_te"], ls="--", label="DLR")
plt.semilogx(spl_spectrum_dtu["frequency"], spl_spectrum_dtu["spl_te"], ls="--", label="DTU")
plt.semilogx(spl_spectrum_iag["frequency"], spl_spectrum_iag["spl_te"], ls="--", label="IAG")
plt.semilogx(spl_spectrum_nrel["frequency"], spl_spectrum_nrel["spl_te"], ls="--", label="NREL")
plt.semilogx(spl_spectrum_tno["frequency"], spl_spectrum_tno["spl_te"], ls="--", label="TNO")
plt.xlabel("Frequency, [Hz]")
plt.ylabel("SPL, [dB]")
plt.xlim(F_MIN, F_MAX)
plt.ylim(15.0, 55.0)
plt.grid(which="both")
plt.legend()
plt.show()

# Plot the inflow turbulence noise directivity pattern
plt.polar(theta_wrap, oaspl_le_turbine_wrap, label="Thesis", zorder=2.1)
plt.polar(spl_directivity_dlr["observer_azimuth"], spl_directivity_dlr["oaspl_le"], ls="--", color="tab:green", label="DLR")
plt.polar(spl_directivity_dtu["observer_azimuth"], spl_directivity_dtu["oaspl_le"], ls="--", color="tab:red",label="DTU")
plt.polar(spl_directivity_iag["observer_azimuth"], spl_directivity_iag["oaspl_le"], ls="--", color="tab:purple",label="IAG")
plt.polar(spl_directivity_tno["observer_azimuth"], spl_directivity_tno["oaspl_le"], marker="o", ls="None", color="tab:pink", label="TNO")
plt.xlim(0.0, 2.0 * np.pi)
plt.ylim(0.0, 50.0)
plt.thetagrids(azimuths, labels=labels)
plt.legend(loc="upper right", bbox_to_anchor=(1.35, 1.15))
plt.setp(plt.gca().get_xticklabels()[0], ha="left")
plt.setp(plt.gca().get_xticklabels()[6], ha="right")
plt.show()

# Plot the TBLTE noise directivity pattern
plt.polar(theta_wrap, oaspl_te_turbine_wrap, label="Thesis", zorder=2.1)
plt.polar(spl_directivity_dlr["observer_azimuth"], spl_directivity_dlr["oaspl_te"], ls="--", color="tab:green", label="DLR")
plt.polar(spl_directivity_dtu["observer_azimuth"], spl_directivity_dtu["oaspl_te"], ls="--", color="tab:red",label="DTU")
plt.polar(spl_directivity_iag["observer_azimuth"], spl_directivity_iag["oaspl_te"], ls="--", color="tab:purple",label="IAG")
plt.polar(spl_directivity_tno["observer_azimuth"], spl_directivity_tno["oaspl_te"], marker="o", ls="None", color="tab:pink", label="TNO")
plt.xlim(0.0, 2.0 * np.pi)
plt.ylim(0.0, 50.0)
plt.thetagrids(azimuths, labels=labels)
plt.legend(loc="upper right", bbox_to_anchor=(1.35, 1.15))
plt.setp(plt.gca().get_xticklabels()[0], ha="left")
plt.setp(plt.gca().get_xticklabels()[6], ha="right")
plt.show()

# Plot the displacement thickness on the lower surface
plt.plot(radius, delta_star_lower, label="Thesis", zorder=2.1)
plt.plot(displacement_thickness_3ds["radius"], displacement_thickness_3ds["delta_star_lower"], ls="--", label="3DS")
plt.plot(displacement_thickness_dlr["radius"], displacement_thickness_dlr["delta_star_lower"], marker="o", ls="None", label="DLR")
plt.plot(displacement_thickness_dtu["radius"], displacement_thickness_dtu["delta_star_lower"], marker="o", ls="None", label="DTU")
plt.plot(displacement_thickness_iag["radius"], displacement_thickness_iag["delta_star_lower"], marker="o", ls="None", label="IAG")
plt.plot(displacement_thickness_tno["radius"], displacement_thickness_tno["delta_star_lower"], marker="o", ls="None", color="tab:pink", label="TNO")
plt.xlabel("Radius, [m]")
plt.ylabel("Displacement Thickness, [m]")
plt.xlim(15.0, 40.0)
plt.ylim(0.0, 0.04)
plt.grid(which="both")
plt.legend()
plt.show()

# Plot the displacement thickness on the upper surface
plt.plot(radius, delta_star_upper, label="Thesis", zorder=2.1)
plt.plot(displacement_thickness_3ds["radius"], displacement_thickness_3ds["delta_star_upper"], ls="--", label="3DS")
plt.plot(displacement_thickness_dlr["radius"], displacement_thickness_dlr["delta_star_upper"], marker="o", ls="None", label="DLR")
plt.plot(displacement_thickness_dtu["radius"], displacement_thickness_dtu["delta_star_upper"], marker="o", ls="None", label="DTU")
plt.plot(displacement_thickness_iag["radius"], displacement_thickness_iag["delta_star_upper"], marker="o", ls="None", label="IAG")
plt.plot(displacement_thickness_tno["radius"], displacement_thickness_tno["delta_star_upper"], marker="o", ls="None", color="tab:pink", label="TNO")
plt.xlabel("Radius, [m]")
plt.ylabel("Displacement Thickness, [m]")
plt.xlim(15.0, 40.0)
plt.ylim(0.0, 0.04)
plt.grid(which="both")
plt.legend()
plt.show()

# Plot the wall pressure spectrum on the lower surface
plt.semilogx(frequency, Phi_pp_lower, label="Thesis", zorder=2.1)
plt.semilogx(wall_pressure_spectrum_3ds["frequency"], wall_pressure_spectrum_3ds["Phi_pp_lower"], ls="--", label="3DS")
plt.semilogx(wall_pressure_spectrum_dtu["frequency"], wall_pressure_spectrum_dtu["Phi_pp_lower"], ls="--", color="tab:red", label="DTU")
plt.semilogx(wall_pressure_spectrum_iag["frequency"], wall_pressure_spectrum_iag["Phi_pp_lower"], ls="--", color="tab:purple", label="IAG")
plt.xlabel("Frequency, [Hz]")
plt.ylabel("SPL, [dB]")
plt.xlim(F_MIN, F_MAX)
plt.ylim(60.0, 110.0)
plt.grid(which="both")
plt.legend()
plt.show()

# Plot the wall pressure spectrum on the upper surface
plt.semilogx(frequency, Phi_pp_upper, label="Thesis", zorder=2.1)
plt.semilogx(wall_pressure_spectrum_3ds["frequency"], wall_pressure_spectrum_3ds["Phi_pp_upper"], ls="--", label="3DS")
plt.semilogx(wall_pressure_spectrum_dtu["frequency"], wall_pressure_spectrum_dtu["Phi_pp_upper"], ls="--", color="tab:red", label="DTU")
plt.semilogx(wall_pressure_spectrum_iag["frequency"], wall_pressure_spectrum_iag["Phi_pp_upper"], ls="--", color="tab:purple", label="IAG")
plt.xlabel("Frequency, [Hz]")
plt.ylabel("SPL, [dB]")
plt.xlim(F_MIN, F_MAX)
plt.ylim(60.0, 110.0)
plt.grid(which="both")
plt.legend()
plt.show()
