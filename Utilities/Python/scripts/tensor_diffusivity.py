"""Analytical face fluxes for tensor_diffusivity.fds."""

import csv
from pathlib import Path


DELTA = 0.25  # m
C_NL = 0.083
TEMPERATURE_0 = 300.0  # K
TEMPERATURE_GRADIENT = 10.0  # K/m
MASS_FRACTION_GRADIENT = 0.01  # 1/m
MOLECULAR_DIFFUSIVITY = 1.0e-5  # m2/s
CONDUCTIVITY = 0.01  # W/(m K)
SPECIFIC_HEAT = 1000.0  # J/(kg K)
VELOCITY_CURVATURE = 1.0  # 1/(m s); u=z*z/2, v=-z*z, w=3*z*z/2
DENSITY_0 = 1.0  # kg/m3


def temperature(z):
    return TEMPERATURE_0 + TEMPERATURE_GRADIENT * z


def density(z):
    return DENSITY_0 * TEMPERATURE_0 / temperature(z)


def face_density(z):
    return 0.5 * (density(z - DELTA / 2) + density(z + DELTA / 2))


def thermal_flux(z):
    """Physical heat flux at a z face, including molecular conduction (W/m2)."""
    diffusivity = 3 * C_NL * DELTA**2 * VELOCITY_CURVATURE * z
    return -(CONDUCTIVITY + face_density(z) * SPECIFIC_HEAT * diffusivity) * TEMPERATURE_GRADIENT


def reference_rows():
    rows = []
    for i in range(9):
        z_face = -1.0 + i * DELTA
        diffusivity_z = 3 * C_NL * DELTA**2 * VELOCITY_CURVATURE * z_face
        jz = -face_density(z_face) * (MOLECULAR_DIFFUSIVITY + diffusivity_z) * MASS_FRACTION_GRADIENT
        row = {"z_face": z_face, "jz": jz, "qz": thermal_flux(z_face)}
        if i < 8:
            z = z_face + DELTA / 2
            jx = -density(z) * C_NL * DELTA**2 * VELOCITY_CURVATURE * z * MASS_FRACTION_GRADIENT
            heat_source = (thermal_flux(z - DELTA / 2) - thermal_flux(z + DELTA / 2)) / DELTA
            row.update(z_center=z, jx=jx, jy=-2 * jx,
                       divergence=heat_source / (density(z) * SPECIFIC_HEAT * temperature(z)))
        rows.append(row)
    return rows


if __name__ == "__main__":
    output = Path(__file__).resolve().parents[3] / "Verification/Turbulence/tensor_diffusivity.csv"
    columns = ["z_center", "jx", "jy", "divergence", "z_face", "jz", "qz"]
    with output.open("w", newline="") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(columns)
        for row in reference_rows():
            writer.writerow(f"{row[column]:.12e}" if column in row else "NaN" for column in columns)
