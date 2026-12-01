"""Week 9 example: two buffered RC poles with a non-inverting output gain of 2."""

from pathlib import Path
import sys

import numpy as np

# Week 9 keeps the op-amp model and the shared RC solver in separate folders.
WEEK9 = Path(__file__).resolve().parent
sys.path.insert(0, str(WEEK9 / "API" / "circuit_simulator"))
sys.path.insert(0, str(WEEK9 / "circuit_simulator"))

from capacitor import Capacitor
from ideal_op_amp import IdealOpAmp
from linear_solvers import ac_sweep, backward_euler, dc_solve
from mna_assembler import MNAAssembler
from resistor import Resistor
from voltage_source import VoltageSource


R = 10_000.0                 # ohms, for both RC sections
C = 100e-9                   # farads, for both RC sections
VIN = 0.5                    # volts, for DC and the transient step
DT = 10e-6                   # seconds
TSTOP = 10e-3                # seconds


def build_circuit():
    circuit = MNAAssembler()
    circuit.add_element(VoltageSource("Vs", "in", "0", VIN))

    # U1 is a follower: it isolates the first RC section from the second.
    circuit.add_element(Resistor("R1", "in", "p1", R))
    circuit.add_element(Capacitor("C1", "p1", "0", C))
    circuit.add_element(IdealOpAmp("U1", "p1", "buf", "buf"))

    # U2 senses p2. The feedback divider sets the gain to 1 + Rf/Rg = 2.
    circuit.add_element(Resistor("R2", "buf", "p2", R))
    circuit.add_element(Capacitor("C2", "p2", "0", C))
    circuit.add_element(IdealOpAmp("U2", "p2", "fb", "out"))
    circuit.add_element(Resistor("Rf", "out", "fb", 10_000.0))
    circuit.add_element(Resistor("Rg", "fb", "0", 10_000.0))
    circuit.add_element(Resistor("RL", "out", "0", 2_000.0))
    return circuit


def run_analyses():
    circuit = build_circuit()
    G, M, b_dc = circuit.assemble_system()
    nodes = circuit.node_map
    vs = nodes.get_branch_index("Vs")

    dc = dc_solve(G, b_dc)

    # A 1 V AC input makes the complex output numerically equal to Vout/Vin.
    pole_hz = 1 / (2 * np.pi * R * C)
    cutoff_hz = pole_hz * np.sqrt(np.sqrt(2) - 1)
    frequencies = np.unique(np.r_[np.geomspace(1, 10_000, 161),
                                  cutoff_hz, pole_hz, 10, 1_000])
    b_ac = np.zeros_like(b_dc, dtype=complex)
    b_ac[vs] = 1.0
    ac = ac_sweep(G, M, b_ac, frequencies)

    # At t=0+, both capacitors are uncharged. Vs already drives R1.
    # All downstream voltages and op-amp output currents are initially zero.
    x0 = np.zeros_like(b_dc)
    x0[nodes.get_index("in")] = VIN
    x0[vs] = -VIN / R
    times, transient = backward_euler(G, M, lambda t: b_dc, x0, DT, TSTOP)
    return nodes, dc, frequencies, ac, times, transient


def main():
    nodes, dc, frequencies, ac, times, transient = run_analyses()
    out = nodes.get_index("out")
    buf = nodes.get_index("buf")
    tau = R * C

    # Compare every AC and transient sample with the continuous-time solution.
    expected_ac = 2 / (1 + 2j * np.pi * frequencies * tau) ** 2
    expected_step = 2 * VIN * (1 - (1 + times / tau) * np.exp(-times / tau))
    np.testing.assert_allclose(dc[[buf, out]], [VIN, 2 * VIN])
    np.testing.assert_allclose(ac[:, out], expected_ac, rtol=1e-9, atol=1e-12)
    np.testing.assert_allclose(transient[:, out], expected_step, rtol=0, atol=0.002)
    error = np.max(np.abs(transient[:, out] - expected_step))

    print(f"DC: V(buf) = {dc[buf]:.4f} V, V(out) = {dc[out]:.4f} V")
    print("AC: frequency (Hz)   gain (V/V)   phase (deg)")
    pole_hz = 1 / (2 * np.pi * tau)
    cutoff_hz = pole_hz * np.sqrt(np.sqrt(2) - 1)
    for frequency in (10, cutoff_hz, pole_hz, 1000):
        i = np.argmin(abs(frequencies - frequency))
        print(f"    {frequencies[i]:13.3f}   {abs(ac[i, out]):10.5f}"
              f"   {np.angle(ac[i, out], deg=True):11.2f}")
    print("Transient: time (ms)   V(buf) (V)   V(out) (V)   analytical (V)")
    for time_ms in (0, 1, 2, 5, 10):
        i = round(time_ms * 1e-3 / DT)
        print(f"          {times[i] * 1000:9.2f}   {transient[i, buf]:10.5f}"
              f"   {transient[i, out]:10.5f}   {expected_step[i]:14.5f}")
    print(f"Max step-response error: {error * 1000:.3f} mV")
    print("DC, AC and transient checks passed.")


if __name__ == "__main__":
    main()
