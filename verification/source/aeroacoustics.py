"""
Author:   T. Moreira da Fonte Fonseca Teles
Email:    tmoreiradafont@tudelft.nl
Date:     2026-05-05
License:  GNU GPL 3.0
"""

import pandas as pd
import matplotlib.pyplot as plt
import numpy as np

from source.acoustics.frequency import a_weighting
from source.qblade.simulation import Simulation
from source.settings import QBLADE_SIMULATION_PATH, AEROACOUSTIC_RESULTS_PATH, F_MAX, F_MIN
from verification.source.settings import CAA_SPECTRUM_3DS_PATH, CAA_SPECTRUM_DLR_PATH
from verification.source.settings import CAA_SPECTRUM_DTU_PATH, CAA_SPECTRUM_IAG_PATH
from verification.source.settings import CAA_SPECTRUM_NREL_PATH, CAA_SPECTRUM_TNO_PATH
from verification.source.settings import CAA_DIRECTIVITY_DLR_PATH, CAA_DIRECTIVITY_DTU_PATH
from verification.source.settings import CAA_DIRECTIVITY_IAG_PATH, CAA_DIRECTIVITY_TNO_PATH


# Custom labels 
LABELS = {
    0: "0°\nDownstream",
    90: "90°\nLeft",
    180: "180°\nUpstream",
    270: "270°\nRight",
}

# Read the QBlade simulation
simulation = Simulation(QBLADE_SIMULATION_PATH)
turbine = simulation.turbine

# Read the simulation results
data = np.load(AEROACOUSTIC_RESULTS_PATH)

# Read the verification data
caa_spectrum_3ds = pd.read_csv(CAA_SPECTRUM_3DS_PATH)
caa_spectrum_dlr = pd.read_csv(CAA_SPECTRUM_DLR_PATH)
caa_spectrum_dtu = pd.read_csv(CAA_SPECTRUM_DTU_PATH)
caa_spectrum_iag = pd.read_csv(CAA_SPECTRUM_IAG_PATH)
caa_spectrum_nrel = pd.read_csv(CAA_SPECTRUM_NREL_PATH)
caa_spectrum_tno = pd.read_csv(CAA_SPECTRUM_TNO_PATH)

caa_directivity_dlr = pd.read_csv(CAA_DIRECTIVITY_DLR_PATH)
caa_directivity_dtu = pd.read_csv(CAA_DIRECTIVITY_DTU_PATH)
caa_directivity_iag = pd.read_csv(CAA_DIRECTIVITY_IAG_PATH)
caa_directivity_tno = pd.read_csv(CAA_DIRECTIVITY_TNO_PATH)

# Extract the data
azimuth = data["azimuth"]
frequency = data["frequency"]
radius = data["radius"]
spl_le = data["spl_le"]
spl_te = data["spl_te"]
x_o = data["x_o"]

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

# Determine the observer azimuths
theta = np.arctan2(x_o[1, 0, :], x_o[0, 0, :])

# Wrap the observer azimuths and SPLs
theta_wrap = np.append(theta, theta[0])
oaspl_le_turbine_wrap = np.append(oaspl_le_turbine, oaspl_le_turbine[0])
oaspl_te_turbine_wrap = np.append(oaspl_te_turbine, oaspl_te_turbine[0])

# Create the azimuth labels
azimuths = np.arange(0, 360, 30)
labels = []

for azimuth in azimuths:
    labels.append(LABELS.get(azimuth, rf"${azimuth}°$"))

# Plot the inflow turbulence noise spectra
plt.semilogx(frequency, spl_le_turbine[:, 0], label="Thesis", zorder=2.1)
plt.semilogx(caa_spectrum_3ds["frequency"], caa_spectrum_3ds["spl_le"], ls="--", label="3DS")
plt.semilogx(caa_spectrum_dlr["frequency"], caa_spectrum_dlr["spl_le"], ls="--", label="DLR")
plt.semilogx(caa_spectrum_dtu["frequency"], caa_spectrum_dtu["spl_le"], ls="--", label="DTU")
plt.semilogx(caa_spectrum_iag["frequency"], caa_spectrum_iag["spl_le"], ls="--", label="IAG")
plt.semilogx(caa_spectrum_nrel["frequency"], caa_spectrum_nrel["spl_le"], ls="--", label="NREL")
plt.semilogx(caa_spectrum_tno["frequency"], caa_spectrum_tno["spl_le"], ls="--", label="TNO")
plt.xlabel("Frequency, [Hz]")
plt.ylabel("SPL, [dB]")
plt.xlim(F_MIN, F_MAX)
plt.ylim(15.0, 55.0)
plt.grid(which="both")
plt.legend()
plt.show()

# Plot the inflow turbulence noise directivity pattern
plt.polar(theta_wrap, oaspl_le_turbine_wrap, label="Thesis", zorder=2.1)
plt.polar(caa_directivity_dlr["observer_azimuth"], caa_directivity_dlr["oaspl_le"], ls="--", color="tab:green", label="DLR")
plt.polar(caa_directivity_dtu["observer_azimuth"], caa_directivity_dtu["oaspl_le"], ls="--", color="tab:red",label="DTU")
plt.polar(caa_directivity_iag["observer_azimuth"], caa_directivity_iag["oaspl_le"], ls="--", color="tab:purple",label="IAG")
plt.polar(caa_directivity_tno["observer_azimuth"], caa_directivity_tno["oaspl_le"], marker="o", ls="None", color="tab:brown", label="TNO")
plt.xlim(0.0, 2.0 * np.pi)
plt.ylim(0.0, 50.0)
plt.thetagrids(azimuths, labels=labels)
plt.legend(loc="upper right", bbox_to_anchor=(1.35, 1.15))
plt.setp(plt.gca().get_xticklabels()[0], ha="left")
plt.setp(plt.gca().get_xticklabels()[6], ha="right")
plt.show()

# Plot the TBLTE noise spectra
plt.semilogx(frequency, spl_te_turbine[:, 0], label="Thesis", zorder=2.1)
plt.semilogx(caa_spectrum_3ds["frequency"], caa_spectrum_3ds["spl_te"], ls="--", label="3DS")
plt.semilogx(caa_spectrum_dlr["frequency"], caa_spectrum_dlr["spl_te"], ls="--", label="DLR")
plt.semilogx(caa_spectrum_dtu["frequency"], caa_spectrum_dtu["spl_te"], ls="--", label="DTU")
plt.semilogx(caa_spectrum_iag["frequency"], caa_spectrum_iag["spl_te"], ls="--", label="IAG")
plt.semilogx(caa_spectrum_nrel["frequency"], caa_spectrum_nrel["spl_te"], ls="--", label="NREL")
plt.semilogx(caa_spectrum_tno["frequency"], caa_spectrum_tno["spl_te"], ls="--", label="TNO")
plt.xlabel("Frequency, [Hz]")
plt.ylabel("SPL, [dB]")
plt.xlim(F_MIN, F_MAX)
plt.ylim(15.0, 55.0)
plt.grid(which="both")
plt.legend()
plt.show()

# Plot the inflow turbulence noise directivity pattern
plt.polar(theta_wrap, oaspl_te_turbine_wrap, label="Thesis", zorder=2.1)
plt.polar(caa_directivity_dlr["observer_azimuth"], caa_directivity_dlr["oaspl_te"], ls="--", color="tab:green", label="DLR")
plt.polar(caa_directivity_dtu["observer_azimuth"], caa_directivity_dtu["oaspl_te"], ls="--", color="tab:red",label="DTU")
plt.polar(caa_directivity_iag["observer_azimuth"], caa_directivity_iag["oaspl_te"], ls="--", color="tab:purple",label="IAG")
plt.polar(caa_directivity_tno["observer_azimuth"], caa_directivity_tno["oaspl_te"], marker="o", ls="None", color="tab:brown", label="TNO")
plt.xlim(0.0, 2.0 * np.pi)
plt.ylim(0.0, 50.0)
plt.thetagrids(azimuths, labels=labels)
plt.legend(loc="upper right", bbox_to_anchor=(1.35, 1.15))
plt.setp(plt.gca().get_xticklabels()[0], ha="left")
plt.setp(plt.gca().get_xticklabels()[6], ha="right")
plt.show()
