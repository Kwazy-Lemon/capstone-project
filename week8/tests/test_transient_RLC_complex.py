
import csv
from pathlib import Path

import numpy as np

import test_transient_rlc as baseline
from capacitor import Capacitor
from inductor import Inductor
from linear_solvers import backward_euler, trapezoidal_rule
from resistor import Resistor


OUTPUT_DIR = Path(__file__).resolve().parents[1] / "results"
PROBE_NODES = ("n1", "n2", "n3", "n4")
PROBE_INDUCTORS = ("L1", "L2", "L3", "L4")


def build_circuit():
    circuit = baseline.build_circuit()
    circuit.add_element(Resistor("R6", "n2", "a4", 22.0))
    circuit.add_element(Inductor("L4", "a4", "n4", 6.8e-3))
    circuit.add_element(Capacitor("C4", "n4", "gnd", 0.68e-6))
    circuit.add_element(Resistor("R7", "n4", "gnd", 680.0))
    circuit.add_element(Capacitor("C5", "n1", "n3", 0.47e-6))
    return circuit


def main():
    circuit = build_circuit()
    G, M, b_dc = circuit.assemble_system()
    node_map = circuit.node_map
    observed = [node_map.get_index(node) for node in PROBE_NODES]
    observed += [node_map.get_branch_index(name) for name in PROBE_INDUCTORS]
    labels = [f"V_{node}_V" for node in PROBE_NODES]
    labels += [f"I_{name}_A" for name in PROBE_INDUCTORS]

    # Zero capacitor voltages and inductor currents give zero stored energy.
    # Vin is already 5 V at t=0. With I(L1)=0, R1 has zero initial voltage drop.
    x0 = np.zeros_like(b_dc)
    x0[node_map.get_index("in")] = baseline.INPUT_V
    x0[node_map.get_index("a1")] = baseline.INPUT_V

    def source_at(_time):
        return b_dc

    OUTPUT_DIR.mkdir(parents=True, exist_ok=True)
    headers = ["time_s", "Vin_V"]
    for label in labels:
        headers.extend((f"BE_{label}", f"TR_{label}"))

    for step_us in baseline.TIME_STEPS_US:
        dt = step_us * 1e-6
        t_be, states_be = backward_euler(G, M, source_at, x0.copy(), dt, baseline.STOP_TIME_S)
        t_tr, states_tr = trapezoidal_rule(G, M, source_at, x0.copy(), dt, baseline.STOP_TIME_S)
        if not np.array_equal(t_be, t_tr):
            raise ValueError("BE and TR must use the same time grid.")
        if not (np.array_equal(states_be[0], x0) and np.array_equal(states_tr[0], x0)):
            raise ValueError("Both solvers must retain the supplied initial state.")

        columns = [t_be, np.full_like(t_be, baseline.INPUT_V)]
        for index in observed:
            columns.extend((states_be[:, index], states_tr[:, index]))

        output = OUTPUT_DIR / f"rlc_complex_h_{step_us}us.csv"
        with output.open("w", newline="", encoding="utf-8") as file:
            writer = csv.writer(file)
            writer.writerow(headers)
            writer.writerows(zip(*columns))
        print(f"h={step_us:2d} us: {len(t_be):5d} samples per method -> {output}")


if __name__ == "__main__":
    main()
