"""Eclipse status around the orbit: python -m unittest discover tests"""

import sys
import unittest
from pathlib import Path
from types import SimpleNamespace

import numpy as np
from astropy import units as u
from astropy.coordinates import get_body_barycentric_posvel
from astropy.time import Time

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from digital_twin.orbit_propagator.orbit_propagator import OrbitPropagator  # noqa: E402

EPOCH = Time("2028-05-01 09:00:00", scale="tdb")
RADIUS_KM = 6878.0  # shadow edge: asin(6378 / 6878) = 68 deg from the direction opposite to the Sun


def eclipse_at(angle_deg: float) -> bool:
    """Status of a satellite at this angle from the direction of the Sun."""
    sun = (get_body_barycentric_posvel("Sun", EPOCH)[0] - get_body_barycentric_posvel("Earth", EPOCH)[0]).xyz
    sun = (sun / np.linalg.norm(sun)).value
    side = np.cross(sun, [0, 0, 1])
    side /= np.linalg.norm(side)
    angle = np.deg2rad(angle_deg)
    r = RADIUS_KM * (np.cos(angle) * sun + np.sin(angle) * side)
    v = 7.6 * (-np.sin(angle) * sun + np.cos(angle) * side)
    orbit = SimpleNamespace(epoch=EPOCH, r=r * u.km, v=v * u.km / u.s)
    return bool(OrbitPropagator.calculate_eclipse_status(SimpleNamespace(current_orbit=orbit))[0])


class EclipseTest(unittest.TestCase):
    def test_sunlit_on_the_day_side_and_at_the_terminator(self) -> None:
        for angle in (0, 45, 80, 90, 105, 255, 270, 315):
            self.assertFalse(eclipse_at(angle), angle)

    def test_dark_behind_the_earth(self) -> None:
        for angle in (117, 135, 180, 225, 243):
            self.assertTrue(eclipse_at(angle), angle)


if __name__ == "__main__":
    unittest.main()
