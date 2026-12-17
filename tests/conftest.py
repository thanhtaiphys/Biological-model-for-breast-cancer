"""Headless Matplotlib backend for pytest."""

from __future__ import annotations

import matplotlib

matplotlib.use("Agg")
