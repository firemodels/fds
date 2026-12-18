"""Check translated and rotated boxes in the geom_mult verification output."""

import argparse
from itertools import product
from pathlib import Path

import numpy as np
from scipy.io import FortranFile


def check_geometry(directory):
    directory = Path(directory)
    with FortranFile(directory / 'geom_mult_1.ge', 'r') as geometry:
        np.testing.assert_array_equal(geometry.read_ints(np.int32), [1])
        np.testing.assert_array_equal(geometry.read_ints(np.int32), [2])
        np.testing.assert_array_equal(geometry.read_ints(np.int32), [0, 0, 1])
        geometry.read_reals(np.float32)
        n_vertices, n_faces, _ = geometry.read_ints(np.int32)
        vertices = geometry.read_reals(np.float32).astype(float).reshape(-1, 3)
        faces = geometry.read_ints(np.int32).reshape(-1, 3) - 1
        surfaces = geometry.read_ints(np.int32)
    with FortranFile(directory / 'geom_mult_1.ge2', 'r') as geometry_ids:
        np.testing.assert_array_equal(geometry_ids.read_ints(np.int32), [n_faces])
        ids = geometry_ids.read_ints(np.int32)

    np.testing.assert_array_equal([n_vertices, n_faces], [13 * 8, 13 * 12])
    np.testing.assert_array_equal(np.unique(ids), np.arange(1, 14))
    corners = np.array(list(product((-0.4, 0.4), (-0.3, 0.3), (0.0, 1.0))))
    # Coordinates in the Smokeview geometry file are stored in single precision.
    tolerance = 2e-6

    for box in range(13):
        if box < 3:
            center = np.array([-3.0 + 3.0 * box, -5.0, 0.0])
            angle = 0.0
        else:
            theta = np.deg2rad(36.0 * (box - 3))
            center = np.array([3.0 * np.cos(theta), 3.0 * np.sin(theta), 0.0])
            angle = theta + np.pi / 2
        rotation = np.array([[np.cos(angle), -np.sin(angle), 0.0],
                             [np.sin(angle), np.cos(angle), 0.0],
                             [0.0, 0.0, 1.0]])
        expected = corners @ rotation.T + center
        box_faces = faces[ids == box + 1]
        actual = vertices[np.unique(box_faces)]
        distances = np.linalg.norm(actual[:, None, :] - expected[None, :, :], axis=2)
        np.testing.assert_allclose(distances.min(axis=0), 0.0, atol=tolerance)
        np.testing.assert_allclose(distances.min(axis=1), 0.0, atol=tolerance)

        triangles = vertices[box_faces]
        area_vectors = np.cross(triangles[:, 1] - triangles[:, 0], triangles[:, 2] - triangles[:, 0])
        relative_centers = triangles.mean(axis=1) - (center + [0.0, 0.0, 0.5])
        if not np.all(np.einsum('ij,ij->i', area_vectors, relative_centers) > 0.0):
            raise AssertionError(f'Box {box + 1} has an inward face normal')
        volume = np.einsum('ij,ij->', triangles[:, 0], area_vectors) / 6.0
        np.testing.assert_allclose(volume, 0.48, atol=tolerance)

        # FRONT is the second surface defined in geom_mult.fds.
        red = surfaces[ids == box + 1] == 2
        np.testing.assert_equal(red.sum(), 2)
        red_normals = area_vectors[red] / np.linalg.norm(area_vectors[red], axis=1)[:, None]
        expected_normal = rotation @ [0.0, 1.0, 0.0]
        np.testing.assert_allclose(red_normals, np.tile(expected_normal, (2, 1)), atol=tolerance)

    print('geom_mult: 3 translated boxes and 10 inward-facing rotated boxes passed.')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--directory', type=Path,
                        default=Path(__file__).resolve().parents[3] / 'Verification' / 'Complex_Geometry')
    check_geometry(parser.parse_args().directory)
