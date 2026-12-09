from __future__ import annotations

from pathlib import Path
from typing import Any, Dict, Optional


def simulate_fmu_file(
    fmu_path: str | Path,
    stop_time: float = 10.0,
    step_size: Optional[float] = None,
    start_values: Optional[Dict[str, Any]] = None,
    output_variables: Optional[list[str]] = None,
) -> Any:
    """Simulate a compiled FMI 1.0/2.0/3.0 FMU using the official FMPy library."""
    from fmpy import simulate_fmu

    return simulate_fmu(
        str(fmu_path),
        stop_time=stop_time,
        step_size=step_size,
        start_values=start_values or {},
        output=output_variables,
    )
