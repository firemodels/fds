
# Atmospheric Boundary Layer profiles, based on M-O theory as described in
# "Falcon Series Data Report", GRI-89/0138, June 1990.
# These plots are used as illustrations in the FDS User's Guide.

import re
from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import fdsplotlib

plot_style = fdsplotlib.get_plot_style('fds')

outdir = '../../Verification/Atmospheric_Effects/'
pltdir = '../../Manuals/FDS_User_Guide/SCRIPT_FIGURES/'

basein  = outdir + 'atmospheric_boundary_layer'
baseout = pltdir + 'atmospheric_boundary_layer'

for i in range(1, 5):  # Loop from 1 to 4 (inclusive)

    git_file = outdir + f'atmospheric_boundary_layer_{i}_git.txt'
    version_string = fdsplotlib.get_version_string(git_file)

    datafile = basein + '_' + str(i)
    outfile = baseout + '_' + str(i)

    M1 = pd.read_csv(datafile + '_devc.csv', sep=',', skiprows=1)
    M2 = pd.read_csv(datafile + '_line.csv', sep=',', skiprows=1)

    # Read the prescribed external field so the comparison is independent of the simulated reference velocity.
    wind = re.search(r'&WIND\b(.*?)/', Path(datafile + '.fds').read_text(), re.DOTALL | re.IGNORECASE).group(1)

    def wind_value(name):
        value = re.search(r'\b' + re.escape(name) + r'\s*=\s*([^,\s/]+)', wind, re.IGNORECASE).group(1)
        return float(value.replace('D', 'E').replace('d', 'e'))

    z_r = wind_value('Z_REF')
    u_r = wind_value('SPEED')
    T_r = wind_value('TMP_REF') + 273.15
    L = wind_value('L')
    z_0 = wind_value('Z_0')
    fvec = wind_value('FORCE_VECTOR(1)')

    rho_0 = 1.2
    g = 9.81
    kappa = 0.41
    p_inf = 101325.
    p_0 = 100000.
    qdot = {1: 50, 2: -50, 3: 25, 4: -25}
    T_low = {1: 12, 2: 15, 3: 12, 4: 15}
    T_high = {1: 22, 2: 25, 3: 22, 4: 25}
    u_high = {1: 25, 2: 25, 3: 25, 4: 25}
    s = 32.62*z_0

    def stability_corrections(z):
        if L < 0:
            x = (1 - 16*z/L)**0.25
            psi_m = 2*np.log((1+x)/2) + np.log((1+x**2)/2) - 2*np.arctan(x) + np.pi/2
            psi_h = 2*np.log((1+x**2)/2)
        else:
            psi_m = -5*z/L
            psi_h = psi_m
        return psi_m, psi_h

    # Match READ_WIND and MONIN_OBUKHOV_SIMILARITY, including their pressure and exponent conventions.
    psi_m_r, psi_h_r = stability_corrections(z_r)
    u_star = kappa*u_r/(np.log(z_r/z_0) - psi_m_r)
    theta_r = T_r*(p_inf/(p_inf - rho_0*g*z_r))**0.286
    theta_0 = theta_r/(1 + u_star**2*(np.log(z_r/z_0) - psi_h_r)/(g*kappa**2*L))
    theta_star = u_star**2*theta_0/(g*kappa*L)

    z = np.unique(np.concatenate((np.geomspace(z_0, 400., 201), M2.iloc[:, 0].values, [z_r])))
    psi_m, psi_h = stability_corrections(z)
    u = np.maximum((u_star/kappa)*(np.log(z/z_0) - psi_m), 0.)
    theta = theta_0 + (theta_star/kappa)*(np.log(z/z_0) - psi_h)
    T = theta*(p_0/(p_0 - rho_0*g*z))**(-0.285)

    u_error = M2.iloc[:, 1].values - np.interp(M2.iloc[:, 0].values, z, u)
    T_error = M2.iloc[:, 2].values - (np.interp(M2.iloc[:, 0].values, z, T) - 273.15)
    print(f'atmospheric_boundary_layer Case {i}: velocity RMS error = {np.sqrt(np.mean(u_error**2)):.6f} m/s; '
          f'temperature RMS error = {np.sqrt(np.mean(T_error**2)):.6f} K; '
          f'maximum velocity error = {np.max(np.abs(u_error)):.6f} m/s')

    z_top = M2.iloc[-1, 0]
    ERROR = np.max(np.abs(u_error))
    if ERROR > 3.:
        print(f'Python Warning: atmospheric_boundary_layer Case {i} velocity out of tolerance. ERROR = {ERROR} m/s')

    fig = fdsplotlib.plot_to_fig(x_data=M2.iloc[:, 1].values, y_data=M2.iloc[:, 0].values, marker_style='k-', data_label='FDS',
                                 x_label='Velocity (m/s)', y_label='Height (m)',
                                 x_min=0, x_max=u_high[i], y_min=0, y_max=400,
                                 revision_label=version_string,
                                 legend_location='lower right')

    fdsplotlib.plot_to_fig(x_data=u, y_data=z, figure_handle=fig, marker_style='k--', data_label='M-O Theory')

    ax1 = fig.axes[0]

    common_text_args = {
        "transform": ax1.transAxes,
        "fontfamily": "serif",
        "fontsize": plot_style["Key_Font_Size"],
        "usetex": True,
    }

    ax1.text(0.05, 0.90, f'Case {i}', **common_text_args)
    ax1.text(0.05, 0.80, f'$F={fvec:.6f}' + r'\; \mathrm{Pa/m}$', **common_text_args)
    ax1.text(0.05, 0.70, f'$s={s:.2f}' + r'\; \mathrm{m}$', **common_text_args)
    ax1.text(0.05, 0.60, f'$\\dot{{q}}_{{\\rm c}}^{{\\prime\\prime}}={qdot[i]/1000:.3f}' + r'\; \mathrm{kW/m}^2$', **common_text_args)
    ax1.text(0.05, 0.50, f'$u({z_r:.0f}' + r'\; \mathrm{m})=' + f'{u_r:.1f}' + r'\; \mathrm{m/s}$', **common_text_args)
    ax1.text(0.05, 0.40, f'$L={L:.0f}$ m', **common_text_args)
    ax1.text(0.05, 0.30, f'$z_0={z_0:.3f}$ m', **common_text_args)

    plt.savefig(outfile + '_vel.pdf', format='pdf')
    plt.close()

    # Create figure 2 for temperature

    ERROR = abs(np.interp(z_top, z, T) - 273.15 - M2.iloc[-1, 2])
    if ERROR > 1.0:
        print(f'Python Warning: atmospheric_boundary_layer Case {i} temperature out of tolerance. ERROR = {ERROR} K')

    fig = fdsplotlib.plot_to_fig(x_data=M2.iloc[:,2].values, y_data=M2.iloc[:,0].values, marker_style='k-', data_label='FDS',
                                 x_label='Temperature (°C)', y_label='Height (m)', 
                                 x_min=T_low[i], x_max=T_high[i], y_min=0, y_max=400,
                                 revision_label=version_string,
                                 legend_location='lower left')

    fdsplotlib.plot_to_fig(x_data=T - 273.15, y_data=z, figure_handle=fig, marker_style='k--', data_label='M-O Theory')

    ax2 = fig.axes[0]

    common_text_args = {
        "transform": ax2.transAxes,
        "fontfamily": "serif",
        "fontsize": plot_style["Key_Font_Size"],
        "usetex": True,
    }

    ax2.text(0.05, 0.90, f'Case {i}', **common_text_args)
    ax2.text(0.05, 0.80, f'$T({z_r:.0f}' + r'\; \mathrm{m})=' + f'{T_r-273.15:.1f}' + r'\;^\circ$C', **common_text_args)

    plt.savefig(outfile + '_tmp.pdf', format='pdf')
    plt.close()

