"""Check equivalent roughness inputs and continuity of the shifted wall model."""

import argparse
from pathlib import Path

import numpy as np
import pandas as pd


def check_cases(results):
    for case in ("wall_model_rough", "geom_wall_model_rough"):
        data = pd.read_csv(results / f"{case}_devc.csv", skiprows=1)
        if not np.isfinite(data.to_numpy()).all():
            raise AssertionError(f"{case}: nonfinite device output")
        np.testing.assert_allclose(data["Time"].iloc[-1], 0.01, rtol=0, atol=1e-10)
        suffixes = ["1", "2", "3"]
        if case == "wall_model_rough":
            suffixes.append("utau")
        equivalence_error = max(
            np.max(np.abs(data[f"model_{s}"] - data[f"roughness_{s}"]))
            for s in suffixes
        )
        if equivalence_error > 1e-8:
            raise AssertionError(f"{case}: roughness input error {equivalence_error:g} m/s")
        continuity_error = max(
            np.max(np.abs(data[f"below_{s}"] - data[f"above_{s}"]))
            for s in ("1", "2", "3")
        )
        if continuity_error > 1e-6:
            raise AssertionError(f"{case}: s=h continuity error {continuity_error:g} m/s")
        if case == "wall_model_rough":
            # The initial uniform velocity makes the analytic comparison independent of interpolation.
            for prefix, z0_over_h in (("model", 1.), ("roughness", 1.),
                                      ("below", 0.9999 / 32.62), ("above", 1.0001 / 32.62)):
                expected = 0.41 / np.log1p(1. / z0_over_h)
                np.testing.assert_allclose(data[f"{prefix}_utau"].iloc[0], expected,
                                           rtol=0, atol=1e-10, err_msg=f"{prefix}: initial friction velocity")
        print(f"{case}: PASS; input equivalence {equivalence_error:.3g} m/s; "
              f"s=h velocity difference {continuity_error:.3g} m/s")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--results", type=Path, default=Path("../../Verification/Turbulence"))
    args = parser.parse_args()
    check_cases(args.results)
