"""Interpolate *provided*, verifiable published data; never create data."""
from pathlib import Path
from .composition import weight_to_mole, WEIGHT_FRACTIONS


def adapt(input_path, c1, c2, output_path):
    import numpy as np
    import pandas as pd
    from scipy.interpolate import PchipInterpolator
    df = pd.read_csv(input_path)
    if "x1" not in df or len(df) < 2:
        raise ValueError("CSV must have x1 and at least two source points")
    df = df.sort_values("x1")
    x = df.x1.to_numpy(dtype=float)
    if not np.isfinite(x).all() or (x < 0).any() or (x > 1).any() or (np.diff(x) <= 0).any():
        raise ValueError("x1 must have unique finite values in [0,1]")
    target = np.array([weight_to_mole(w, c1, c2) for w in WEIGHT_FRACTIONS])
    if target.min() < x.min() or target.max() > x.max():
        raise ValueError("Source compositions do not cover the requested weight fractions; no extrapolation allowed")
    output = pd.DataFrame({"w1": WEIGHT_FRACTIONS, "x1": target})
    columns = [col for col in df.columns if col != "x1"]
    if not columns:
        raise ValueError("No property columns found")
    for col in columns:
        y = pd.to_numeric(df[col], errors="raise").to_numpy(dtype=float)
        if not np.isfinite(y).all():
            raise ValueError(f"Property {col}: non-finite values")
        output[col] = PchipInterpolator(x, y)(target)
    output.to_csv(output_path, index=False)
    return output
