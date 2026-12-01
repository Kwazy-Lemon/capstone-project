"""Exercise RC transient analysis through the public API."""

from pathlib import Path
import sys
import unittest

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "circuit_simulator"))
from api import Capacitor, Circuit, Resistor, VoltageSource


class TestTransientAPI(unittest.TestCase):
    def test_rc_charging(self):
        resistance = 1000.0
        capacitance = 1e-6
        vin = 5.0
        dt = 10e-6
        tstop = 5e-3
        circuit = Circuit()
        circuit.add(VoltageSource("Vs", "in", "gnd", vin))
        circuit.add(Resistor("R1", "in", "out", resistance))
        circuit.add(Capacitor("C1", "out", "gnd", capacitance))

        for initial_voltage in (0.0, 1.5):
            with self.subTest(initial_voltage=initial_voltage):
                times, result = circuit.transient(
                    dt, tstop, capacitor_voltages={"C1": initial_voltage}
                )
                np.testing.assert_allclose(times, np.linspace(0.0, tstop, 501))
                vout = result.voltage("out")
                self.assertAlmostEqual(vout[0], initial_voltage)
                expected = vin + (initial_voltage - vin) * np.exp(
                    -times / (resistance * capacitance)
                )
                np.testing.assert_allclose(vout, expected, rtol=0, atol=0.01)
                np.testing.assert_allclose(result.current("Vs"), (vout - vin) / resistance)
                np.testing.assert_allclose(result.voltage("in"), vin)
                np.testing.assert_array_equal(result.voltage("gnd"), np.zeros_like(times))

        self.assertAlmostEqual(circuit.dc().voltage("out"), vin)


if __name__ == "__main__":
    unittest.main()
