import os
import sys
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import fdsplotlib

plot_style = fdsplotlib.get_plot_style('fds')

# Paths and identifiers
outdir = '../../Verification/WUI/'
pltdir = '../../Manuals/FDS_Verification_Guide/SCRIPT_FIGURES/'

# Simulation parameters
modes = ['ellipse', 'vector']  # LEVEL_SET_PROJECTION_MODE of the LS_<mode>_<U>ms cases
# With strong wind or slope, the vector mode front from a point ignition has a corner at its head: the flanks on
# either side meet before the front facing the wind or slope can reach the head fire position, so the corner advances
# more slowly than the head fire spread rate. FDS reproduces the upslope corner, which lies diagonal to the grid. The
# downwind corner lies along the x axis, where the fireline normal from the level set gradient points directly
# downwind at the tip, so FDS advances it at the head fire spread rate, about 8 % beyond the expected position. This
# difference does not decrease with grid refinement, so the vector mode has a wider tolerance.
tolerance = {'ellipse': 0.1, 'vector': 0.15}  # maximum relative error in spread rate
U_vals = [0, 5]  # wind speeds (m/s)
R0 = 0.05  # zero-wind, zero-slope spread rate (m/s)
theta_w = 90  # wind compass direction (deg)
theta_s = 45  # compass direction of increasing slope (deg)
slope_angles = [0, 30]  # degrees of slope tested
theta_dev = np.arange(0, 360, 45)  # device angles
dist_h = 4.0  # horizontal distance from the ignition point to the devices (m)
HT = 0.2  # fuel layer height (m)

# Global parameters of fuel bed
sigma = 50.0  # svr (1/cm)
beta = 0.01  # packing ratio (-)

# Rothermel wind and slope factor coefficients
beta_ratio = beta / (0.20395 * sigma ** -0.8189)
B = 0.15988 * sigma ** 0.54
C = 7.47 * np.exp(-0.8711 * sigma ** 0.55)
E = 0.715 * np.exp(-0.01094 * sigma)
C_S = 5.275 * beta ** -0.3


def compass_vector(theta_deg):
    """Unit vector (x, y) for a compass direction measured clockwise from +y."""
    return np.sin(np.deg2rad(theta_deg)), np.cos(np.deg2rad(theta_deg))


def midflame_wind(U):
    """Midflame wind speed (m/s) from the 6.1 m wind speed (wind adjustment factor)."""
    return U * 1.83 / np.log((20 + 1.18 * HT) / (0.43 * HT))


def wind_factor(U_mf):
    """Rothermel wind factor for a midflame wind speed in m/s."""
    return C * (3.281 * 60.0 * U_mf) ** B * beta_ratio ** -E


def terrain_gradient(slope):
    """Terrain gradient (dz/dx, dz/dy) of a slope oriented to theta_s."""
    sx, sy = compass_vector(theta_s)
    return sx * np.tan(np.deg2rad(slope)), sy * np.tan(np.deg2rad(slope))


def ellipse_front(U, slope):
    """Horizontal fire front (x, y) one second after a point ignition for the Richards elliptical model."""
    U_mf = midflame_wind(U)
    wx, wy = compass_vector(theta_w)
    dzdx, dzdy = terrain_gradient(slope)

    # Wind and slope factor vectors, and the head fire spread rate along the surface
    phi_w = wind_factor(U_mf)
    dzds = np.sqrt(dzdx ** 2 + dzdy ** 2)
    phi_s_x = C_S * dzdx * dzds
    phi_s_y = C_S * dzdy * dzds
    R = R0 * (1.0 + np.sqrt((phi_w * wx + phi_s_x) ** 2 + (phi_w * wy + phi_s_y) ** 2))

    # Virtual wind: midflame wind plus the wind speed that gives the slope factor
    phi_s = np.sqrt(phi_s_x ** 2 + phi_s_y ** 2)
    U_s = 0.3048 / 60.0 * (phi_s / C * beta_ratio ** E) ** (1 / B) if phi_s > 0 else 0.0
    u_v = U_mf * wx + (U_s * phi_s_x / phi_s if phi_s > 0 else 0.0)
    v_v = U_mf * wy + (U_s * phi_s_y / phi_s if phi_s > 0 else 0.0)
    U_v = np.sqrt(u_v ** 2 + v_v ** 2)
    twv = np.deg2rad(90.0 - np.degrees(np.arctan2(v_v, u_v)))

    LB = 0.936 * np.exp(0.2566 * U_v) + 0.461 * np.exp(-0.1548 * U_v) - 0.397
    LB = float(np.clip(LB, 1.0, 8.0))
    HB = (LB + np.sqrt(LB ** 2 - 1.0)) / (LB - np.sqrt(LB ** 2 - 1.0))
    b = 0.5 * (R + R / HB)
    a = b / LB
    c = b - R / HB

    # Spread rate along the surface for each fireline tangent (x_s, y_s)
    ang = np.deg2rad(np.linspace(0.0, 360.0, 3601))  # include 360 so the plotted curve closes
    x_s = np.cos(ang)
    y_s = np.sin(ang)
    D = (a ** 2 * (x_s * np.sin(twv) + y_s * np.cos(twv)) ** 2 +
         b ** 2 * (x_s * np.cos(twv) - y_s * np.sin(twv)) ** 2) ** -0.5
    R_x = D * (a ** 2 * np.cos(twv) * (x_s * np.sin(twv) + y_s * np.cos(twv)) -
               b ** 2 * np.sin(twv) * (x_s * np.cos(twv) - y_s * np.sin(twv))) + c * np.sin(twv)
    R_y = D * (-a ** 2 * np.sin(twv) * (x_s * np.sin(twv) + y_s * np.cos(twv)) -
               b ** 2 * np.cos(twv) * (x_s * np.cos(twv) - y_s * np.sin(twv))) + c * np.cos(twv)

    # Horizontal projection, R/sqrt(1+s^2), where s is the terrain slope in the direction of spread
    s_dir = (dzdx * R_x + dzdy * R_y) / np.sqrt(R_x ** 2 + R_y ** 2)
    return R_x / np.sqrt(1.0 + s_dir ** 2), R_y / np.sqrt(1.0 + s_dir ** 2)


def vector_front(U, slope):
    """Horizontal fire front (x, y) one second after a point ignition. The front spreads along its normal n at
    R0*(1 + phi_w + phi_s), using the wind and slope components along n. The front is the Wulff shape of the
    horizontal normal spread rate F(n): the region behind every straight front x.n = F(n), so its extent in
    direction d is the minimum of F(n)/(n.d) over normals with n.d > 0."""
    U_mf = midflame_wind(U)
    wx, wy = compass_vector(theta_w)
    dzdx, dzdy = terrain_gradient(slope)

    # Horizontal spread rate for each normal direction n
    n_x, n_y = compass_vector(np.linspace(0.0, 360.0, 1441))
    s_n = dzdx * n_x + dzdy * n_y
    U_n = np.maximum(0.0, U_mf * (wx * n_x + wy * n_y))
    F = R0 * (1.0 + wind_factor(U_n) + C_S * np.maximum(0.0, s_n) ** 2) / np.sqrt(1.0 + s_n ** 2)

    # Extent of the front in each direction d
    d_x, d_y = compass_vector(np.arange(0, 361))
    n_dot_d = np.outer(d_x, n_x) + np.outer(d_y, n_y)
    W = np.min(np.where(n_dot_d > 1.e-6, F / np.where(n_dot_d > 1.e-6, n_dot_d, 1.0), np.inf), axis=1)
    return W * d_x, W * d_y


front_functions = {'ellipse': ellipse_front, 'vector': vector_front}
colors = ['k', 'r', 'b', 'g']

# Each case has two independent meshes, one flat and one with a 30 degree slope, with devices named <slope>deg_<angle>
for mode in modes:
    error_table = pd.DataFrame({'angle': theta_dev})

    for U in U_vals:
        fig = None

        CHID = f'LS_{mode}_{U}ms'
        devc_file = os.path.join(outdir, f'{CHID}_devc.csv')
        if not os.path.exists(devc_file):
            print(f'Error: File {devc_file} does not exist. Skipping case.')
            sys.exit()

        DEVC = pd.read_csv(devc_file, skiprows=1)

        # Revision string
        git_file = os.path.join(outdir, f'{CHID}_git.txt')
        version_string = fdsplotlib.get_version_string(git_file)

        for idx_s, slope in enumerate(slope_angles):

            # Horizontal spread rates from arrival time at each device (use last row of DEVC)
            arrival_times = DEVC[[f'{slope:02d}deg_{t:03d}' for t in theta_dev]].iloc[-1].to_numpy(dtype=float)
            r_h = dist_h / arrival_times

            # Plot horizontal distance traveled in 10 seconds (Cartesian), relative to the ignition point
            dev_x, dev_y = compass_vector(theta_dev)
            if fig is None:
                fig = fdsplotlib.plot_to_fig(
                    x_data=10.0 * r_h * dev_x,
                    y_data=10.0 * r_h * dev_y,
                    marker_style=f'{colors[idx_s]}o',
                    x_min=-2,
                    x_max=10,
                    y_min=-4,
                    y_max=5,
                    revision_label=version_string,
                    plot_title=f'Level set spread rate ({CHID})',
                    x_label='x (m)',
                    y_label='y (m)',
                    data_label=fr'FDS {slope:d}$^\circ$',
                    legend_location='lower right',
                )
            else:
                fdsplotlib.plot_to_fig(x_data=10.0 * r_h * dev_x,
                                       y_data=10.0 * r_h * dev_y,
                                       marker_style=f'{colors[idx_s]}o',
                                       data_label=fr'FDS {slope:d}$^\circ$',
                                       figure_handle=fig)

            # Expected horizontal fire front after 10 s
            x_th, y_th = front_functions[mode](U, slope)
            fdsplotlib.plot_to_fig(x_data=10.0 * x_th,
                                   y_data=10.0 * y_th,
                                   marker_style=f'{colors[idx_s]}-',
                                   data_label=fr'Expected {slope:d}$^\circ$',
                                   figure_handle=fig)

            # Expected horizontal spread rate at the device angles
            theta_th = np.mod(90.0 - np.degrees(np.arctan2(y_th, x_th)), 360.0)
            sort_idx = np.argsort(theta_th)
            R_h = np.interp(theta_dev, theta_th[sort_idx], np.sqrt(x_th ** 2 + y_th ** 2)[sort_idx], period=360.0)
            error_table[fr'{U} m/s; {slope:d}$^\circ$'] = np.abs(r_h - R_h) / R_h

        # Plot ignition point
        ax = plt.gca()
        ax.plot(0.0, 0.0, 'rx', label='_nolegend_')

        # Add wind annotation arrow (only if wind > 0)
        if U > 0:
            ax.annotate('wind', xytext=(2.0, -3.5), xy=(4.0, -3.5), xycoords='data',
                        ha='center', va='center',
                        arrowprops=dict(arrowstyle='->', color='k', lw=1.0))

        # Add slope annotation arrow for the sloped mesh
        dx = 2.0 * np.cos(np.deg2rad(theta_s))
        dy = 2.0 * np.sin(np.deg2rad(theta_s))
        ax.annotate('slope', xytext=(0.0, -3.5), xy=(0.0 + dx, -3.5 + dy),
                    ha='center', va='center', color=colors[1],
                    arrowprops=dict(arrowstyle='->', color=colors[1], lw=1.0))

        # Save per-wind figure
        fig.savefig(os.path.join(pltdir, f'level_set_{mode}_{U}ms.pdf'), format='pdf')
        plt.close(fig)

    # Tolerance check
    cols = [c for c in error_table.columns if c != 'angle']
    max_err = float(np.max(error_table[cols].to_numpy()))
    if max_err > tolerance[mode]:
        print(f'Python Warning: LS_{mode} is out of tolerance. Max error = {max_err:.3f}')

    # Error plot
    fig_err = fdsplotlib.plot_to_fig(x_data=error_table['angle'].to_numpy(),
                                     y_data=error_table[cols[0]].to_numpy(),
                                     marker_style=f'{colors[0]}-',
                                     revision_label=version_string,
                                     plot_title=f'Level set spread error (LS_{mode})',
                                     x_label=r'compass angle ($^\circ$)',
                                     y_label='relative error (-)',
                                     y_min=0,
                                     y_max=0.15,
                                     data_label=cols[0])

    for i, c in enumerate(cols[1:], start=1):
        fdsplotlib.plot_to_fig(x_data=error_table['angle'].to_numpy(),
                               y_data=error_table[c].to_numpy(),
                               marker_style=f'{colors[i % len(colors)]}-',
                               data_label=c,
                               figure_handle=fig_err)

    fig_err.savefig(os.path.join(pltdir, f'level_set_{mode}_error.pdf'), format='pdf')
    plt.close(fig_err)
