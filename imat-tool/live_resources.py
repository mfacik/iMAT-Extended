"""Thread-safe, per-run resource settings. No environment mutations or solver imports."""
from dataclasses import dataclass
from math import isfinite
from threading import Lock


@dataclass(frozen=True)
class ResourceSettings:
    workers: int = 0        # 0 = automatic
    threads: int = 0        # 0 = automatic, future workers only
    reserve_gib: float = 2.0
    estimate_gib: float = 4.0
    cpu_target: float = 90.0

    def __post_init__(self):
        for name in ("workers", "threads"):
            v = getattr(self, name)
            if isinstance(v, bool) or not isinstance(v, int) or not 0 <= v <= 1024:
                raise ValueError(f"{name}: use 0 (automatic) or a positive integer up to 1024")
        for name, low, high in (("reserve_gib", 0.25, 1024),
                                ("estimate_gib", 0.25, 1024), ("cpu_target", 20, 100)):
            v = getattr(self, name)
            if not isfinite(v) or not low <= v <= high:
                raise ValueError(f"{name} must be between {low} and {high}")


class LiveResources:
    def __init__(self):
        self._lock = Lock()
        self._settings = None

    def get(self):
        with self._lock:
            return self._settings

    def apply(self, settings):
        if not isinstance(settings, ResourceSettings):
            raise TypeError("Expected ResourceSettings")
        with self._lock:
            self._settings = settings
