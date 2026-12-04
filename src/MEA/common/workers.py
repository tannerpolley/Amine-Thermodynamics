"""Worker budget shared by MEA process pools and Engine fits."""

import os


def worker_count() -> int:
    try:
        workers = int(os.getenv("AGENT_HEAVY_CORES", ""))
    except ValueError:
        workers = 0
    return workers if workers > 0 else min(3, os.cpu_count() or 1)
