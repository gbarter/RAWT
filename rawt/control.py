"""The controller as linear transfer functions from the speed of the rotor to pitch and torque."""

import numpy as np


class Controller:
    """Pitch and torque control at one operating point.

    Below rated power the torque follows the square of the speed, which keeps the tip speed ratio.  Above, a PI controller sets the
    pitch angle, with constant torque or constant power.

    Parameters
    ----------
    control : rawt.Control or None
    rotor : rawt.Rotor
    Omega, pitch, torque
        operating point: rotor speed (rad/s), pitch (rad) and torque on the side of the rotor (Nm)
    full_load : bool
        above rated power
    """

    def __init__(self, control, rotor, Omega, pitch, torque, full_load):
        self.kp = self.ki = 0.0
        self.filter = getattr(control, "speed_filter", None)
        self.dQ = 0.0
        if Omega > 0 and full_load and control is not None:
            deg = np.degrees(pitch)
            # the gains are for the generator and are negative, as their input is the reference minus the speed
            self.kp = -np.interp(deg, control.pitch_angle, control.pitch_kp) * rotor.gear_ratio
            self.ki = -np.interp(deg, control.pitch_angle, control.pitch_ki) * rotor.gear_ratio
            self.dQ = -torque / Omega if control.constant_power else 0.0
        elif Omega > 0 and not full_load:
            self.dQ = 2 * torque / Omega

    def __call__(self, w):
        """Pitch (rad) and torque (Nm) for a speed of 1 rad/s of the rotor, at angular frequencies w."""
        s = 1j * w
        low = 1.0 if not self.filter else 1 / (1 + s / self.filter)
        return (self.kp + self.ki / s) * low, self.dQ * low * np.ones(len(w))
