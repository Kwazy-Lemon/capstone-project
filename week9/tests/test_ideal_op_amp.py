"""Test the ideal op-amp through the week8 public API."""

from pathlib import Path
import sys
import unittest

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "circuit_simulator"))
from api import Capacitor, Circuit, IdealOpAmp, Resistor, VoltageSource


class TestIdealOpAmp(unittest.TestCase):
    def test_voltage_follower(self):
        circuit = Circuit()
        circuit.add(VoltageSource("Vs", "in", "0", 0.75))
        # Connect the output directly to the inverting input.
        circuit.add(IdealOpAmp("U1", "in", "out", "out"))

        self.assertAlmostEqual(circuit.dc().voltage("out"), 0.75)

    def test_noninverting_gain(self):
        circuit = Circuit()
        circuit.add(VoltageSource("Vs", "in", "0", 0.1))
        circuit.add(IdealOpAmp("U1", "in", "fb", "out"))
        circuit.add(Resistor("Rf", "out", "fb", 9_000.0))
        circuit.add(Resistor("Rg", "fb", "0", 1_000.0))

        # Gain = 1 + Rf / Rg = 10. The ideal input draws no current.
        dc = circuit.dc()
        self.assertAlmostEqual(dc.voltage("out"), 1.0)
        self.assertAlmostEqual(dc.voltage("fb"), 0.1)
        self.assertAlmostEqual(dc.current("Vs"), 0.0)
        self.assertAlmostEqual(dc.current("U1"), -100e-6)

    def test_inverting_gain(self):
        circuit = Circuit()
        circuit.add(VoltageSource("Vs", "in", "0", 0.2))
        circuit.add(IdealOpAmp("U1", "0", "fb", "out"))
        circuit.add(Resistor("Rin", "in", "fb", 2_000.0))
        circuit.add(Resistor("Rf", "out", "fb", 10_000.0))

        # The feedback node is at virtual ground. Gain = -Rf / Rin = -5.
        dc = circuit.dc()
        self.assertAlmostEqual(dc.voltage("fb"), 0.0)
        self.assertAlmostEqual(dc.voltage("out"), -1.0)

    def test_loaded_voltage_follower(self):
        circuit = Circuit()
        circuit.add(VoltageSource("Vs", "in", "0", 2.0))
        circuit.add(IdealOpAmp("U1", "in", "out", "out"))
        circuit.add(Resistor("RL", "out", "0", 2_000.0))

        # The op-amp supplies 1 mA to the load. The input source supplies none.
        dc = circuit.dc()
        self.assertAlmostEqual(dc.voltage("out"), 2.0)
        self.assertAlmostEqual(dc.current("U1"), -1e-3)
        self.assertAlmostEqual(dc.current("Vs"), 0.0)

    def test_inverting_low_pass_ac(self):
        circuit = Circuit()
        resistance = 10_000.0
        capacitance = 100e-9
        circuit.add(VoltageSource("Vs", "in", "0", 0.0))
        circuit.add(IdealOpAmp("U1", "0", "fb", "out"))
        circuit.add(Resistor("Rin", "in", "fb", resistance))
        circuit.add(Resistor("Rf", "out", "fb", resistance))
        circuit.add(Capacitor("Cf", "out", "fb", capacitance))

        # Cf is in parallel with Rf, giving gain -1 / (1 + j*f/fc).
        cutoff = 1 / (2 * np.pi * resistance * capacitance)
        ac = circuit.ac([cutoff / 10, cutoff, cutoff * 10], {"Vs": 1.0})
        expected = -1 / (1 + 1j * np.array([0.1, 1.0, 10.0]))
        np.testing.assert_allclose(ac.voltage("out"), expected)


if __name__ == "__main__":
    unittest.main()

