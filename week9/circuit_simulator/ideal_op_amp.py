class IdealOpAmp:
    """Three-terminal ideal op-amp for linear feedback circuits."""

    # MNA solves for the op-amp output current as an extra unknown.
    requires_branch_current = True

    def __init__(self, name, input_plus, input_minus, output):
        self.name = name
        # Store the non-inverting (+), inverting (-), and output terminals.
        self.input_plus = input_plus
        self.input_minus = input_minus
        self.output = output

        # The assembler assigns this index before building the matrix.
        self.branch_index = None

    @property
    def nodes(self):
        # Give the assembler the three nodes it needs to register.
        return self.input_plus, self.input_minus, self.output

    def assign_branch_index(self, index):
        # The same index marks the output current column and the constraint row.
        self.branch_index = index

    def stamp(self, node_map):
        row = self.branch_index
        if row is None:
            raise ValueError(f"branch index has not been assigned to {self.name!r}")

        # Get the matrix index for each terminal. Ground returns None.
        plus = node_map.get_index(self.input_plus)
        minus = node_map.get_index(self.input_minus)
        out = node_map.get_index(self.output)
        entries = []

        # Each entry is (row, column, coefficient).
        # Add +Iout to the output node's current balance (KCL).
        if out is not None:
            entries.append((out, row, 1.0))

        # Write V+ - V- = 0 in the constraint row.
        # The inputs draw zero current, so they add no terms to input-node KCL.
        if plus is not None:
            entries.append((row, plus, 1.0))
        if minus is not None:
            entries.append((row, minus, -1.0))

        # Return the G matrix entries, dynamic terms, and source terms.
        # The last two lists are empty for this ideal model.
        return entries, [], []
