"""Battery level supplied from outside (simulated EPS): python -m unittest discover tests"""

import json
import sys
import unittest
from pathlib import Path
from types import SimpleNamespace

import numpy as np
from astropy import units as u

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from digital_twin.commands import CommandProcessor  # noqa: E402
from digital_twin.spacecraft.eps import Eps  # noqa: E402

PARAMS = json.loads((ROOT / "data/spacecraft/spacecraft_template.json").read_text())["eps"]
STEP = 10 * u.s
SUN = np.array([1.5e8, 0, 0]) * u.km
SAT = np.array([7000, 0, 0]) * u.km


class BatteryInputTest(unittest.TestCase):
    def setUp(self) -> None:
        self.eps = Eps(PARAMS, 0)
        spacecraft = SimpleNamespace(get_eps=lambda: self.eps)
        self.commands = CommandProcessor(SimpleNamespace(spacecraft=spacecraft))

    def send(self, wh) -> bool:
        return self.commands.execute_command({"command": "set_battery_level", "params": {"battery_wh": wh}})[0]

    def step(self, consumed_w=20.0, eclipse=False) -> float:
        self.eps.update_batteries(consumed_w * u.W, STEP, eclipse, 1, SUN, SAT, None, 0, 1)
        return self.eps.get_battery_energy().to_value(u.W * u.hour)

    def test_received_level_replaces_the_own_balance(self) -> None:
        self.assertTrue(self.send(20.0))
        self.assertAlmostEqual(self.step(), 20.0)
        self.assertAlmostEqual(self.step(consumed_w=500.0), 20.0)
        self.assertTrue(self.send(19.5))
        self.assertAlmostEqual(self.step(), 19.5)

    def test_powers_are_still_computed(self) -> None:
        self.send(20.0)
        self.step(consumed_w=3.0)
        self.assertEqual(self.eps.get_power_consumption().to_value(u.W), 3.0)
        self.assertGreater(self.eps.get_power_generation().to_value(u.W), 20.0)
        self.step(eclipse=True)
        self.assertEqual(self.eps.get_power_generation().to_value(u.W), 0.0)

    def test_no_generation_at_the_charge_limit(self) -> None:
        self.send(PARAMS["max_battery"])
        self.step()
        self.assertEqual(self.eps.get_power_generation().to_value(u.W), 0.0)

    def test_without_command_the_balance_is_unchanged(self) -> None:
        start = PARAMS["init_battery_level"]
        self.assertAlmostEqual(self.step(consumed_w=36.0, eclipse=True), start - 0.1)
        generated = None
        level = self.step(consumed_w=0.0)
        generated = self.eps.get_power_generation().to_value(u.W)
        self.assertAlmostEqual(level, start - 0.1 + generated * 10 / 3600)

    def test_impossible_levels_are_refused(self) -> None:
        for wh in (-0.1, PARAMS["total_energy"] + 0.1, float("nan"), "full", None):
            self.assertFalse(self.send(wh), wh)
        self.assertAlmostEqual(self.step(consumed_w=36.0, eclipse=True), PARAMS["init_battery_level"] - 0.1)
        self.assertTrue(self.send(0.0))
        self.assertTrue(self.send(PARAMS["total_energy"]))


if __name__ == "__main__":
    unittest.main()
