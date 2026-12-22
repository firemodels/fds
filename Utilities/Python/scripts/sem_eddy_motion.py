"""Illustrate the synthetic eddies in sem_eddy_motion.fds.

Run the companion FDS case, then invoke this script with --results pointing to
its output directory and --output-dir pointing to the desired figure directory.
The figures replay the deterministic inlet construction. They do not identify
or track vortex boundaries in the computed LES flow.
"""

import argparse
import csv
import json
import re
from dataclasses import dataclass
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.animation import FuncAnimation, PillowWriter
from matplotlib.patches import Ellipse
from mpl_toolkits.mplot3d.art3d import Poly3DCollection
import numpy as np


@dataclass
class Demo:
    count: int
    seed: int
    dt: float
    end: float
    speed: float
    length: float
    span: np.ndarray
    stress: np.ndarray


def read_demo(path):
    """Read the restricted, single-mesh constant-speed companion case."""
    text = re.sub(r'!.*', '', path.read_text())
    number = r'[-+]?(?:\d+\.?\d*|\.\d+)(?:[Ee][-+]?\d+)?'

    def block(name):
        matches = re.findall(r'&' + name + r'\b(.*?)/', text, re.I | re.S)
        if not matches:
            raise ValueError(f'Missing {name} namelist')
        return matches

    def values(source, key, count=1):
        pattern = re.escape(key) + r'\s*=\s*(' + number + (r'\s*,\s*' + number) * (count - 1) + ')'
        match = re.search(pattern, source, re.I)
        if not match:
            raise ValueError(f'Missing or unsupported {key}')
        return np.array([float(v) for v in match.group(1).split(',')])

    meshes, vents, surfaces = block('MESH'), block('VENT'), block('SURF')
    if len(meshes) != 1 or len(surfaces) != 1 or re.search(r'&(MULT|WIND)\b', text, re.I):
        raise ValueError('Use the single-mesh, constant-SURF-velocity companion case.')
    inlet = vents[0]
    bounds = values(inlet, 'XB', 6)
    if not np.allclose(bounds[[0, 1, 2, 4]], 0.) or np.any(bounds[[3, 5]] <= 0.):
        raise ValueError('The first VENT must be the rectangular inlet at x=0, with y,z starting at zero.')
    if not np.array_equal(values(meshes[0], 'IJK', 3), [12, 12, 12]):
        raise ValueError('Use the companion case with its 12 by 12 by 12 mesh.')
    probe = block('DEVC')
    if len(probe) != 1 or not np.allclose(values(probe[0], 'XYZ', 3), [0., bounds[3] * 5.5 / 12, bounds[5] * 5.5 / 12]):
        raise ValueError('Use the companion case with its single inlet probe at cell (6,6).')
    if not re.search(r'LOCK_TIME_STEP\s*=\s*\.TRUE\.', block('TIME')[0], re.I):
        raise ValueError('The replay requires LOCK_TIME_STEP=.TRUE.')
    if not np.allclose(values(surfaces[0], 'TAU_V'), 0.):
        raise ValueError('The replay requires TAU_V=0 and no velocity ramp.')
    if re.search(r'RAMP_|VEL_T|TURBULENCE_INTENSITY|EDDY_GAMMA2', text, re.I):
        raise ValueError('The companion case uses constant normal velocity, dimensional stresses, and automatic shape.')
    stress = np.zeros((3, 3))
    stress[0, 0] = values(inlet, 'REYNOLDS_STRESS(1,1)')[0]
    stress[1, :2] = values(inlet, 'REYNOLDS_STRESS(2,1:2)', 2)
    stress[2, :3] = values(inlet, 'REYNOLDS_STRESS(3,1:3)', 3)
    stress = stress + np.tril(stress, -1).T
    return Demo(int(values(inlet, 'N_EDDY')[0]), int(values(block('MISC')[0], 'RND_SEED')[0]),
                values(block('TIME')[0], 'DT')[0], values(block('TIME')[0], 'T_END')[0],
                -values(surfaces[0], 'VEL')[0], values(inlet, 'L_EDDY')[0], bounds[[3, 5]], stress)


def sem_u01(eddy, cycle, component, seed):
    """Source/func.f90 SEM_U01 for TOTAL_INDEX=1, with 64-bit wraparound."""
    mask = (1 << 64) - 1
    key = (seed + 0x9E3779B97F4A7C15) & mask
    key ^= (0xBF58476D1CE4E5B9 * eddy) & mask
    key = (key + 0x94D049BB133111EB * cycle) & mask
    key ^= (0xD2B74407B1CE6E93 * component) & mask
    key = (key + 0x9E3779B97F4A7C15) & mask
    key ^= key >> 30
    key = (key * 0xBF58476D1CE4E5B9) & mask
    key ^= key >> 27
    key = (key * 0x94D049BB133111EB) & mask
    key ^= key >> 31
    return (key >> 11) / 9007199254740992.


def principal_shape(demo):
    values, rotation = np.linalg.eigh(demo.stress)
    values, rotation = values[::-1], rotation[:, ::-1]
    if values[-1] <= 0:
        raise ValueError('This illustration requires a positive-definite stress tensor.')
    if rotation[0, 0] < 0:
        rotation[:, 0] *= -1
    if np.linalg.det(rotation) < 0:
        rotation[:, 2] *= -1
    gamma2 = max(1., values[0] / values[1:].sum())
    lengths = np.array([demo.length, demo.length / np.sqrt(gamma2), demo.length / np.sqrt(gamma2)])
    return gamma2, values, rotation, lengths


def replay(demo):
    """Replay EDDY_POSITION and constant-speed advection at the locked time step."""
    cycles = int(round(demo.end / demo.dt))
    if demo.speed <= 0 or demo.dt <= 0 or not np.isclose(cycles * demo.dt, demo.end):
        raise ValueError('Require positive speed and an integer number of fixed time steps.')
    positions = np.empty((cycles + 1, demo.count, 3))
    signs = np.empty_like(positions, dtype=int)
    generations = np.zeros((cycles + 1, demo.count), dtype=int)
    low = np.array([-demo.length, 0., 0.])
    high = np.array([demo.length, *demo.span])

    def birth(index, cycle):
        random = np.array([sem_u01(index + 1, cycle, c, demo.seed) for c in range(1, 4)])
        center = low + (high - low) * random
        if cycle:
            center[0] = low[0]
        intensity_signs = [1 if sem_u01(index + 1, cycle, c, demo.seed) < .5 else -1 for c in range(4, 7)]
        return center, intensity_signs

    for index in range(demo.count):
        positions[0, index], signs[0, index] = birth(index, 0)
    for cycle in range(1, cycles + 1):
        positions[cycle] = positions[cycle - 1] + [demo.speed * demo.dt, 0., 0.]
        signs[cycle] = signs[cycle - 1]
        generations[cycle] = generations[cycle - 1]
        for index in range(demo.count):
            if np.any(positions[cycle, index] < low) or np.any(positions[cycle, index] > high):
                positions[cycle, index], signs[cycle, index] = birth(index, cycle)
                generations[cycle, index] += 1
    return np.arange(cycles + 1) * demo.dt, positions, signs, generations


def check_run(results, demo, gamma2, lengths):
    output = (results / 'sem_eddy_motion.out').read_text()
    if 'FDS completed successfully' not in output:
        raise ValueError('The companion FDS run must complete successfully.')
    shape = re.search(r'EDDY_GAMMA2:\s*(\S+)', output)
    if not shape or not np.isclose(float(shape.group(1)), gamma2, rtol=1e-5):
        raise ValueError('FDS selected a different eddy shape.')
    match = re.search(r'Principal eddy lengths \(m\):\s*(.*)', output)
    if not match or not np.allclose([float(x) for x in match.group(1).split()], lengths, rtol=1e-5):
        raise ValueError('FDS reported different eddy lengths.')
    with (results / 'sem_eddy_motion_steps.csv').open() as stream:
        next(stream)
        rows = list(csv.DictReader(stream))
    cycles = int(round(demo.end / demo.dt))
    if not rows or int(rows[-1]['Time Step']) != cycles:
        raise ValueError('The FDS run did not complete the expected number of locked time steps.')
    for row in rows:
        index = int(row['Time Step'])
        if not np.isclose(float(row['Step Size']), demo.dt):
            raise ValueError('The FDS time-step sequence differs from the replay.')
        if not np.isclose(float(row['Simulation Time']), index * demo.dt, atol=1e-5):
            raise ValueError('The FDS simulation time differs from the replay.')


def intensity_magnitudes(eigenvalues, lengths):
    scaled = eigenvalues / lengths ** 2
    variance = scaled.sum() - 2 * scaled
    variance[variance <= 100 * np.finfo(float).eps * scaled.sum()] = 0.
    return np.sqrt(variance)


def verify_inlet_signal(results, demo, positions, signs, rotation, lengths, eigenvalues):
    """Check the replay against the companion case's actual FDS inlet probe."""
    alpha = intensity_magnitudes(eigenvalues, lengths)
    volume = 2 * demo.length * np.prod(demo.span)
    c1 = np.sqrt(945 * volume / (64 * np.pi * demo.count * np.prod(lengths)))
    # The companion case has a 12 by 12 inlet grid and its probe is at cell (6,6).
    y, z = np.meshgrid((np.arange(12) + .5) * demo.span[0] / 12,
                       (np.arange(12) + .5) * demo.span[1] / 12, indexing='ij')
    points = np.stack([np.zeros_like(y), y, z], axis=-1)
    expected = []
    for cycle in range(1, len(positions)):
        velocity = np.zeros((12, 12, 3))
        for index in range(demo.count):
            xp = (points - positions[cycle, index]) @ rotation / lengths
            shape = np.maximum(0., 1 - np.sum(xp * xp, axis=-1))
            local = lengths * shape[..., None] * np.cross(xp, alpha * signs[cycle, index])
            velocity += c1 * (local @ rotation.T)
        normal = velocity[:, :, 0]
        expected.append(demo.speed + normal[5, 5] - normal.mean())
    actual = np.loadtxt(results / 'sem_eddy_motion_devc.csv', delimiter=',', skiprows=2)
    if actual.shape != (len(positions), 2):
        raise ValueError('Use the companion case with its single inlet probe and DT_DEVC=DT.')
    if not np.allclose(actual[:, 0], np.arange(len(positions)) * demo.dt, atol=1e-8):
        raise ValueError('The device output times differ from the replay.')
    error = np.max(np.abs(actual[1:, 1] - expected))
    if error > 1e-8:
        raise ValueError(f'Replayed inlet velocity does not match FDS: maximum error {error:g} m/s.')
    return float(error)


def draw_side(ax, centers, rotation, lengths, demo, selected, title):
    shape = rotation @ np.diag(lengths ** 2) @ rotation.T
    eigenvalues, vectors = np.linalg.eigh(shape[np.ix_([0, 2], [0, 2])])
    angle = np.degrees(np.arctan2(vectors[1, 1], vectors[0, 1]))
    ax.axvspan(-demo.length, demo.length, color='#f1f3f5', zorder=0)
    ax.axvline(0, color='#007c91', lw=2)
    for index, center in enumerate(centers):
        color = '#bb4d00' if index == selected else '#89949e'
        ax.add_patch(Ellipse(center[[0, 2]], 2 * np.sqrt(eigenvalues[1]), 2 * np.sqrt(eigenvalues[0]),
                             angle=angle, facecolor='none', edgecolor=color,
                             alpha=1 if index == selected else .38, lw=2.5 if index == selected else .8))
    center = centers[selected]
    major = lengths[0] * rotation[[0, 2], 0]
    ax.plot([center[0] - major[0], center[0] + major[0]],
            [center[2] - major[1], center[2] + major[1]], color='#bb4d00', lw=2)
    ax.plot(center[0], center[2], 'o', color='#bb4d00', ms=5)
    ax.annotate('+x advection', xy=(.55, demo.span[1] + .43), xytext=(-.7, demo.span[1] + .43),
                arrowprops={'arrowstyle': '->', 'color': '#303840'}, va='center', fontsize=9)
    ax.text(.05, -.4, 'inlet x = 0', color='#007c91', fontsize=9)
    ax.set(xlim=(-1.3 * demo.length * 2, 1.3 * demo.length * 2), ylim=(-.55, demo.span[1] + .65),
           xlabel='x (m)', ylabel='z (m)', title=title, aspect='equal')
    ax.spines[['top', 'right']].set_visible(False)
    ax.grid(alpha=.13)


def draw_space(ax, centers, rotation, lengths, demo, selected, intensity):
    ax.set(xlim=(-2.1 * demo.length, 2.1 * demo.length), ylim=(-.5, demo.span[0] + .5), zlim=(-.5, demo.span[1] + .5),
           xlabel='x (m)', ylabel='y (m)', zlabel='z (m)')
    ax.set_box_aspect((2.6, demo.span[0] + 1, demo.span[1] + 1))
    ax.view_init(elev=20, azim=-58)
    y, z = demo.span
    ax.add_collection3d(Poly3DCollection([[(0, 0, 0), (0, y, 0), (0, y, z), (0, 0, z)]],
                                        facecolor='#56b8c6', edgecolor='#007c91', alpha=.13))
    for x in (-demo.length, demo.length):
        ax.plot([x] * 5, [0, y, y, 0, 0], [0, 0, z, z, 0], color='#89949e', ls='--', lw=.6)
    for yy in (0, y):
        for zz in (0, z):
            ax.plot([-demo.length, demo.length], [yy, yy], [zz, zz], color='#89949e', ls='--', lw=.6)
    theta = np.linspace(0, 2 * np.pi, 49)
    for index, center in enumerate(centers):
        for a, b in ((0, 1), (0, 2), (1, 2)):
            ring = np.zeros((3, len(theta)))
            ring[a], ring[b] = lengths[a] * np.cos(theta), lengths[b] * np.sin(theta)
            ring = rotation @ ring + center[:, None]
            ax.plot(*ring, color='#bb4d00' if index == selected else '#89949e',
                    lw=1.8 if index == selected else .55, alpha=1 if index == selected else .4)
    center = centers[selected]
    major = rotation[:, 0] * lengths[0]
    ax.plot(*np.column_stack((center - major, center + major)), color='#bb4d00', lw=2.4)
    ax.scatter(*center, color='#bb4d00', s=20)
    # Arrows show the selected eddy's velocity contribution, without the mean flow.
    phi = np.arange(6) * np.pi / 3 + np.pi / 6
    samples = np.vstack([np.column_stack((.6 * np.cos(phi), .6 * np.sin(phi), np.zeros(6))),
                         np.column_stack((.6 * np.cos(phi), np.zeros(6), .6 * np.sin(phi)))])
    locations = (samples * lengths) @ rotation.T + center
    vectors = (lengths * np.cross(samples, intensity)) @ rotation.T
    ax.quiver(*locations.T, *vectors.T, length=.20, normalize=True, color='#6e41a6',
              arrow_length_ratio=.3, linewidth=1.2)
    ax.quiver(-.5, y + .25, z + .25, 1, 0, 0, length=1, color='#303840', arrow_length_ratio=.18)
    ax.text(0, y + .35, z + .3, '1 m/s', fontsize=9)
    ax.text(0, 0, z + .3, 'inlet plane', color='#007c91', fontsize=9)
    ax.set_title('Ellipsoid supports in the eddy box', pad=0)


def draw_selected(ax, rotation, lengths, intensity):
    theta = np.linspace(0, 2 * np.pi, 65)
    for a, b in ((0, 1), (0, 2), (1, 2)):
        ring = np.zeros((3, len(theta)))
        ring[a], ring[b] = lengths[a] * np.cos(theta), lengths[b] * np.sin(theta)
        ax.plot(*(rotation @ ring), color='#bb4d00', lw=1.5, alpha=.75)
    major = rotation[:, 0] * lengths[0]
    ax.plot(*np.column_stack((-major, major)), color='#bb4d00', lw=2.5)
    phi = np.arange(6) * np.pi / 3 + np.pi / 6
    samples = np.vstack([np.column_stack((.6 * np.cos(phi), .6 * np.sin(phi), np.zeros(6))),
                         np.column_stack((.6 * np.cos(phi), np.zeros(6), .6 * np.sin(phi)))])
    locations = (samples * lengths) @ rotation.T
    vectors = (lengths * np.cross(samples, intensity)) @ rotation.T
    ax.quiver(*locations.T, *vectors.T, length=.22, normalize=True, color='#7130b0',
              arrow_length_ratio=.35, linewidth=2)
    limit = 1.1 * lengths[0]
    ax.set(xlim=(-limit, limit), ylim=(-limit, limit), zlim=(-limit, limit),
           xlabel='x - center (m)', ylabel='y - center (m)', zlabel='z - center (m)')
    ax.set_box_aspect((1, 1, 1))
    ax.view_init(elev=20, azim=-58)
    ax.set_title('Selected eddy: fluctuating velocity directions', pad=12)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    root = Path(__file__).resolve().parents[3]
    parser.add_argument('--input', type=Path, default=root / 'Verification/Turbulence/sem_eddy_motion.fds')
    parser.add_argument('--results', type=Path, required=True, help='Completed companion FDS run directory')
    parser.add_argument('--output-dir', type=Path, required=True)
    parser.add_argument('--no-animation', action='store_true')
    args = parser.parse_args()
    demo = read_demo(args.input)
    gamma2, eigenvalues, rotation, lengths = principal_shape(demo)
    check_run(args.results, demo, gamma2, lengths)
    times, positions, signs, generations = replay(demo)
    signal_error = verify_inlet_signal(args.results, demo, positions, signs, rotation, lengths, eigenvalues)
    alpha = intensity_magnitudes(eigenvalues, lengths)
    selected = int(np.argmin(positions[0, :, 0]))
    recycled = np.flatnonzero(np.diff(generations[:, selected]) > 0) + 1
    if not len(recycled):
        raise ValueError('Run long enough for the selected eddy to recycle at least once.')
    crossing = int(np.argmin(np.abs(positions[:recycled[0], selected, 0])))
    angle = np.degrees(np.arctan2(rotation[2, 0], rotation[0, 0]))
    output = args.output_dir
    output.mkdir(parents=True, exist_ok=True)
    metadata = dict(input=str(args.input.resolve()), description='Replay of synthetic inlet construction, not LES vortex tracking',
                    gamma2=gamma2, eigenvalues=eigenvalues.tolist(), semiaxes_m=lengths.tolist(),
                    principal_axes_columns=rotation.tolist(), tilt_xz_degrees=angle, selected_eddy=selected + 1,
                    recycle_times_s=times[recycled].tolist(), seed=demo.seed,
                    maximum_inlet_velocity_error_m_s=signal_error)
    (output / 'sem_eddy_motion.json').write_text(json.dumps(metadata, indent=2) + '\n')
    with (output / 'sem_eddy_motion_tracks.csv').open('w', newline='') as stream:
        writer = csv.writer(stream)
        writer.writerow(['time_s', 'cycle', 'eddy_id', 'generation', 'x_m', 'y_m', 'z_m', 'sign_1', 'sign_2', 'sign_3'])
        for cycle, time in enumerate(times):
            for index in range(demo.count):
                writer.writerow([time, cycle, index + 1, generations[cycle, index], *positions[cycle, index], *signs[cycle, index]])
    plt.rcParams.update({'font.size': 10, 'axes.titlesize': 11, 'figure.facecolor': 'white'})
    figure, axes = plt.subplots(1, 3, figsize=(11, 5.2), layout='constrained')
    for ax, cycle, label in zip(axes, [0, crossing, recycled[0]], ['Initial placement', 'Crossing the inlet', 'Recycled upstream']):
        draw_side(ax, positions[cycle], rotation, lengths, demo, selected, f'{label} | t = {times[cycle]:.2f} s')
    figure.suptitle(f'Fixed ellipsoid orientation: {abs(angle):.1f} degrees below +x\n'
                   f'Orange: eddy {selected + 1}; gray: other eddies; blue: inlet plane', fontsize=12)
    figure.savefig(output / 'sem_eddy_motion.pdf')
    figure.savefig(output / 'sem_eddy_motion.png', dpi=160)
    plt.close(figure)
    figure = plt.figure(figsize=(11, 6.1))
    figure.subplots_adjust(left=.01, right=.97, bottom=.13, top=.83, wspace=.05)
    left = figure.add_subplot(121, projection='3d')
    right = figure.add_subplot(122, projection='3d')
    heading = figure.suptitle('', fontsize=12)
    footer = figure.text(.5, .025, 'Orange: fixed support and major axis. Purple: fluctuating velocity directions (without mean flow).',
                         ha='center', fontsize=9)

    def update(cycle):
        left.clear()
        right.clear()
        draw_space(left, positions[cycle], rotation, lengths, demo, selected, alpha * signs[cycle, selected])
        draw_selected(right, rotation, lengths, alpha * signs[cycle, selected])
        active_signs = ', '.join('0' if magnitude == 0 else ('+' if value > 0 else '-')
                                 for value, magnitude in zip(signs[cycle, selected], alpha))
        heading.set_text(f't = {times[cycle]:.2f} s | eddy {selected + 1} | generation {generations[cycle, selected]}\n'
                         f'Semi-axes {lengths[0]:.3f}, {lengths[1]:.3f}, {lengths[2]:.3f} m | intensity signs ({active_signs})')
        return heading, footer

    changed = [cycle for cycle in recycled
               if np.any(alpha * signs[cycle, selected] != alpha * signs[cycle - 1, selected])]
    if not changed:
        raise ValueError('Run long enough to show recycling with a changed nonzero intensity component.')
    for cycle, name in [(changed[0] - 1, 'before_recycle'), (changed[0], 'after_recycle')]:
        update(cycle)
        figure.savefig(output / f'sem_eddy_motion_{name}.pdf')
        figure.savefig(output / f'sem_eddy_motion_{name}.png', dpi=160)
    if not args.no_animation:
        movie = FuncAnimation(figure, update, frames=len(times), interval=100, repeat=False)
        movie.save(output / 'sem_eddy_motion.gif', writer=PillowWriter(fps=10), dpi=95)
    plt.close(figure)
    print(json.dumps(metadata, indent=2))
    print(f'Figures and replayed trajectories: {output.resolve()}')


if __name__ == '__main__':
    main()
