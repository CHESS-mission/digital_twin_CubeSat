"""Operating mode set from outside (flight software): python -m unittest discover tests"""

import json
import sys
import unittest
from pathlib import Path
from types import SimpleNamespace

import numpy as np
from astropy import units as u
from astropy.time import TimeDelta

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from digital_twin.commands import CommandProcessor  # noqa: E402
from digital_twin.mode_switch import ModeSwitch  # noqa: E402
from digital_twin.spacecraft import Spacecraft  # noqa: E402

PARAMS = json.loads((ROOT / "data/spacecraft/spacecraft_template.json").read_text())
CHARGE, MEASURE, SAFE, UHF, XBAND = range(5)
NADIR_SPIN = 2
SUN = np.array([1.5e8, 0, 0]) * u.km
RV = np.array([7000.0, 0, 0, 0, 7.5, 0])


class FollowModeTest(unittest.TestCase):
    def setUp(self) -> None:
        self.spacecraft = Spacecraft(PARAMS, CHARGE)
        self.switch = ModeSwitch(CHARGE)
        self.commands = CommandProcessor(SimpleNamespace(spacecraft=self.spacecraft, switch_algo=self.switch))

    def send(self, command: str, mode) -> bool:
        return self.commands.execute_command({"command": command, "params": {"mode": mode}})[0]

    def step(self, com_window=False, safe_flag=False) -> int:
        craft = self.spacecraft
        self.switch.switch_mode(
            craft.get_eps(), craft.get_telecom(), craft.get_payload(), craft.get_data_storage(),
            com_window, False, False, safe_flag,
        )
        return self.switch.operating_mode

    def test_followed_mode_holds(self) -> None:
        self.assertTrue(self.send("follow_mode", SAFE))
        self.assertEqual([self.step() for _ in range(3)], [SAFE] * 3)

    def test_own_safe_flag_is_ignored(self) -> None:
        self.send("follow_mode", CHARGE)
        self.assertEqual(self.step(safe_flag=True), CHARGE)

    def test_com_uses_xband_only_with_a_station(self) -> None:
        self.send("follow_mode", UHF)
        self.assertEqual([self.step(com_window=seen) for seen in (True, False, True)], [XBAND, UHF, XBAND])

    def test_com_in_sunlight_without_station(self) -> None:
        self.send("follow_mode", UHF)
        mode = self.step()
        self.spacecraft.update_subsystems(CHARGE, mode, RV, False, False, TimeDelta(10 * u.s), SUN, None, 1)
        self.assertEqual(self.spacecraft.adcs_subsystem.get_attitude(), NADIR_SPIN)
        self.assertGreater(self.spacecraft.get_eps().get_power_consumption().to_value(u.W), 0)

    def test_set_mode_is_refused_while_following(self) -> None:
        self.send("follow_mode", CHARGE)
        self.step()
        self.assertFalse(self.send("set_mode", SAFE))
        self.assertEqual(self.step(), CHARGE)

    def test_invalid_modes_are_refused(self) -> None:
        for mode in (4, -1, "COM", True, 1.0):
            self.assertFalse(self.send("follow_mode", mode), mode)
        self.assertEqual(self.step(safe_flag=True), SAFE)

    def test_released_mode_gives_the_own_logic_back(self) -> None:
        self.send("follow_mode", SAFE)
        self.assertEqual(self.step(), SAFE)
        self.assertTrue(self.send("follow_mode", None))
        self.assertEqual(self.step(), CHARGE)
        self.assertTrue(self.send("set_mode", UHF))

    def test_without_follow_mode_nothing_changes(self) -> None:
        self.assertTrue(self.send("set_mode", SAFE))
        self.assertEqual(self.step(), CHARGE)


if __name__ == "__main__":
    unittest.main()
