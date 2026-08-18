"""MILP search for scalar inner-c differential trails.

The first nonlinear layer uses all active-output inner-c transitions
with b != 0 and arbitrary input offset a.  The pair (0,0) is reserved
for the separate inactive identity choice.  Later nonlinear layers use
the ordinary XOR DDT.
"""

import math
import os
from typing import Callable, List, Tuple, Optional
import gurobipy as gp
from gurobipy import GRB


# ============================================================
# 1. Utility: bit / integer conversions
# ============================================================

def int_to_bits(x: int, m: int) -> List[int]:
    """Return m-bit big-endian bit list of integer x."""
    return [(x >> (m - 1 - i)) & 1 for i in range(m)]


def bits_to_int(bits: List[int]) -> int:
    """Convert big-endian bit list to integer."""
    x = 0
    for b in bits:
        x = (x << 1) | int(b)
    return x


# ============================================================
# 2. Generic table builders
# ============================================================

def build_ddt(sbox: List[int], m: int) -> List[List[int]]:
    """
    Standard DDT:
        DDT[a][b] = #{x : S(x xor a) xor S(x) = b}
    """
    n = 1 << m
    ddt = [[0 for _ in range(n)] for _ in range(n)]
    for a in range(n):
        for x in range(n):
            b = sbox[x ^ a] ^ sbox[x]
            ddt[a][b] += 1
    return ddt


def build_inner_cddt(
    sbox: List[int],
    m: int,
    c: int,
    cell_mul: Callable[[int, int], int],
) -> List[List[int]]:
    """
    Inner-cDDT:
        cDDT[a][b] = #{x : S(c*x xor a) xor S(x) = b}
    """
    n = 1 << m
    cddt = [[0 for _ in range(n)] for _ in range(n)]
    for a in range(n):
        for x in range(n):
            y = cell_mul(c, x)
            b = sbox[y ^ a] ^ sbox[x]
            cddt[a][b] += 1
    return cddt


def weight_table_from_counts(counts: List[List[int]], m: int) -> List[List[float]]:
    """
    Generic weight table:
        W[a][b] = m - log2(counts[a][b]) for count > 0, else +inf.
    """
    n = 1 << m
    W = [[float("inf") for _ in range(n)] for _ in range(n)]
    for a in range(n):
        for b in range(n):
            cnt = counts[a][b]
            if cnt > 0:
                W[a][b] = m - math.log2(cnt)
    return W


# ============================================================
# 2b. First-round active-output inner-c model
# ============================================================

def allowed_round0_transitions(cddt: List[List[int]]) -> List[Tuple[int, int]]:
    """
    Round-0 transition set used in the full active-output model.

    Inactive choice:
        (0,0), interpreted as the separate identity/inactive choice with
        zero weight.

    Active inner-c choices:
        (a,b) with b != 0 and cDDT[a][b] > 0, where a may also be zero.

    Genuine transitions with b = 0 are excluded from the active-output
    search; inactivity is represented separately by the identity choice.
    """
    n = len(cddt)
    out = [(0, 0)]
    for a in range(n):
        for b in range(1, n):
            if cddt[a][b] > 0:
                out.append((a, b))
    return out


def weight_table_round0_chosen_active(cddt: List[List[int]], m: int) -> List[List[float]]:
    """
    Round-0 weight table for the full active-output entry model.

    The sentinel (0,0) represents the separate inactive identity choice and
    has weight 0; it is not interpreted as a genuine IDDT transition. Every
    positive-count active transition with b != 0, including a = 0, receives
    its exact inner-c weight
        m - log2(cDDT[a][b]).
    Genuine transitions with b = 0 are excluded from the active-output model.
    """
    n = len(cddt)
    W = [[float("inf") for _ in range(n)] for _ in range(n)]
    W[0][0] = 0.0

    for a in range(n):
        for b in range(1, n):
            cnt = cddt[a][b]
            if cnt > 0:
                W[a][b] = m - math.log2(cnt)

    return W


def allowed_usual_transitions(ddt: List[List[int]]) -> List[Tuple[int, int]]:
    """
    Later-round allowed transitions: all nonzero-count DDT entries.
    """
    n = len(ddt)
    out = []
    for a in range(n):
        for b in range(n):
            if ddt[a][b] > 0:
                out.append((a, b))
    return out


# ============================================================
# 2c. Transition packing (faster model building)
# ============================================================

def pack_transitions(
    allowed_transitions: List[Tuple[int, int]],
    weight_table: List[List[float]],
    m: int,
):
    bits_cache = [int_to_bits(x, m) for x in range(1 << m)]
    packed = []
    for a, b in allowed_transitions:
        packed.append({
            "a": a,
            "b": b,
            "abits": bits_cache[a],
            "bbits": bits_cache[b],
            "w": weight_table[a][b],
        })
    return packed


def min_active_weight(packed_transitions: List[dict]) -> float:
    vals = [tr["w"] for tr in packed_transitions if not (tr["a"] == 0 and tr["b"] == 0)]
    return min(vals) if vals else 0.0


# ============================================================
# 3. Generic XOR helpers for MILP
# ============================================================

def add_eq(model: gp.Model, x, y, name: str = ""):
    """Add equality x = y."""
    model.addConstr(x == y, name=name)


def add_xor2(model: gp.Model, x, y, z, name: str = ""):
    """
    Add exact binary XOR:
        z = x xor y
    encoded as:
        z = x + y - 2u
    """
    u = model.addVar(vtype=GRB.BINARY, name=f"{name}_aux")
    model.addConstr(z == x + y - 2 * u, name=name)


def add_xor_list(model: gp.Model, xs: List, z, name: str = ""):
    """
    Add exact XOR:
        z = x1 xor x2 xor ... xor xt
    by chaining pairwise XORs.
    """
    if len(xs) == 0:
        model.addConstr(z == 0, name=name)
        return
    if len(xs) == 1:
        model.addConstr(z == xs[0], name=name)
        return

    prev = xs[0]
    for i in range(1, len(xs) - 1):
        tmp = model.addVar(vtype=GRB.BINARY, name=f"{name}_tmp_{i}")
        add_xor2(model, prev, xs[i], tmp, name=f"{name}_xor_{i}")
        prev = tmp

    add_xor2(model, prev, xs[-1], z, name=f"{name}_last")


def add_activity_from_bits(model: gp.Model, bits: List, name: str):
    """
    Exact activity variable:
        act = 1 iff at least one bit in 'bits' is 1
    """
    act = model.addVar(vtype=GRB.BINARY, name=name)

    for idx, bit in enumerate(bits):
        model.addConstr(bit <= act, name=f"{name}_ub_{idx}")

    model.addConstr(act <= gp.quicksum(bits), name=f"{name}_lb")
    return act


# ============================================================
# 4. Generic S-box transition block (packed + strengthened)
# ============================================================

def add_sbox_transition_block_packed(
    model: gp.Model,
    a_bits: List,
    b_bits: List,
    packed_transitions: List[dict],
    prefix: str,
):
    """
    Exact selector-variable MILP block for one S-box transition, using
    prepacked transitions for faster model building.

    Returns:
        (t_vars, local_weight_expr, activity_var)
    """
    m = len(a_bits)
    t = {}

    for tr in packed_transitions:
        a, b = tr["a"], tr["b"]
        t[(a, b)] = model.addVar(vtype=GRB.BINARY, name=f"{prefix}_t_{a}_{b}")

    model.update()

    # exactly one transition
    model.addConstr(
        gp.quicksum(t[(tr["a"], tr["b"])] for tr in packed_transitions) == 1,
        name=f"{prefix}_one_transition",
    )

    # input bits
    for k in range(m):
        model.addConstr(
            a_bits[k] == gp.quicksum(
                tr["abits"][k] * t[(tr["a"], tr["b"])]
                for tr in packed_transitions
            ),
            name=f"{prefix}_link_a_{k}",
        )

    # output bits
    for k in range(m):
        model.addConstr(
            b_bits[k] == gp.quicksum(
                tr["bbits"][k] * t[(tr["a"], tr["b"])]
                for tr in packed_transitions
            ),
            name=f"{prefix}_link_b_{k}",
        )

    # local weight
    w_expr = gp.quicksum(
        tr["w"] * t[(tr["a"], tr["b"])]
        for tr in packed_transitions
    )

    # exact activity from selectors
    act = model.addVar(vtype=GRB.BINARY, name=f"{prefix}_act")
    model.addConstr(
        act == gp.quicksum(
            t[(tr["a"], tr["b"])]
            for tr in packed_transitions
            if not (tr["a"] == 0 and tr["b"] == 0)
        ),
        name=f"{prefix}_act_def",
    )

    return t, w_expr, act


# ============================================================
# 5. Generic linear-layer hook interface
# ============================================================

class LinearLayerSpec:
    """Cipher-independent linear layer interface."""
    def apply(self, model: gp.Model, in_bits: List, out_bits: List, prefix: str):
        raise NotImplementedError

    def strengthen(self, model: gp.Model, in_bits: List, out_bits: List, prefix: str):
        """
        Optional exact redundant constraints to strengthen the MILP.
        Default: no extra constraints.
        """
        return


class BitPermutationLayer(LinearLayerSpec):
    """out_bits[j] = in_bits[perm[j]]"""
    def __init__(self, perm: List[int]):
        self.perm = perm

    def apply(self, model: gp.Model, in_bits: List, out_bits: List, prefix: str):
        assert len(in_bits) == len(out_bits) == len(self.perm)
        for j, src in enumerate(self.perm):
            add_eq(model, out_bits[j], in_bits[src], name=f"{prefix}_perm_{j}")


class BinaryMatrixLayer(LinearLayerSpec):
    """out_bits[j] = xor of in_bits[k] for which M[j][k] = 1"""
    def __init__(self, M: List[List[int]]):
        self.M = M

    def apply(self, model: gp.Model, in_bits: List, out_bits: List, prefix: str):
        n = len(in_bits)
        assert len(out_bits) == n
        assert len(self.M) == n
        for row in self.M:
            assert len(row) == n

        for j in range(n):
            support = [in_bits[k] for k in range(n) if self.M[j][k] == 1]
            add_xor_list(model, support, out_bits[j], name=f"{prefix}_row_{j}")


# ============================================================
# 6. Generic SPN inner-c MILP with custom cell grouping
# ============================================================

class GenericInnerCDifferentialMILP:
    """
    Generic exact MILP for the chosen-active-cells inner-c differential trail search.
    """

    def __init__(
        self,
        sbox: List[int],
        cell_bits: int,
        num_cells: int,
        rounds: int,
        cell_mul: Callable[[int, int], int],
        c: int,
        linear_layer: LinearLayerSpec,
        cell_bit_positions: Optional[List[List[int]]] = None,
        model_name: str = "inner_c_diff_milp",
    ):
        self.sbox = sbox
        self.m = cell_bits
        self.N = num_cells
        self.R = rounds
        self.n = cell_bits * num_cells
        self.cell_mul = cell_mul
        self.c = c
        self.linear_layer = linear_layer

        if cell_bit_positions is None:
            self.cell_bit_positions = [
                [i * self.m + k for k in range(self.m)] for i in range(self.N)
            ]
        else:
            self.cell_bit_positions = cell_bit_positions

        assert len(self.cell_bit_positions) == self.N
        for g in self.cell_bit_positions:
            assert len(g) == self.m

        flat = [x for g in self.cell_bit_positions for x in g]
        assert sorted(flat) == list(range(self.n)), "cell_bit_positions must be a partition of 0..n-1"

        self.model = gp.Model(model_name)
        self.model.Params.OutputFlag = 1

        # tables
        self.ddt = build_ddt(self.sbox, self.m)
        self.cddt = build_inner_cddt(self.sbox, self.m, self.c, self.cell_mul)

        # weights / transitions
        self.W_ddt = weight_table_from_counts(self.ddt, self.m)
        self.W_cddt = weight_table_round0_chosen_active(self.cddt, self.m)

        self.T0 = allowed_round0_transitions(self.cddt)
        self.T = allowed_usual_transitions(self.ddt)

        # packed transitions
        self.T0_packed = pack_transitions(self.T0, self.W_cddt, self.m)
        self.T_packed = pack_transitions(self.T, self.W_ddt, self.m)

        # exact minimum active weights
        self.wmin0 = min_active_weight(self.T0_packed)
        self.wmin = min_active_weight(self.T_packed)

        # flat state variables
        self.a_flat = {}
        self.b_flat = {}

        # stored expressions / activities
        self.weight_terms = []
        self.sbox_activity = {}

    def _add_state_variables(self):
        for r in range(self.R + 1):
            for j in range(self.n):
                self.a_flat[(r, j)] = self.model.addVar(
                    vtype=GRB.BINARY, name=f"a_{r}_{j}"
                )

        for r in range(self.R):
            for j in range(self.n):
                self.b_flat[(r, j)] = self.model.addVar(
                    vtype=GRB.BINARY, name=f"b_{r}_{j}"
                )

        self.model.update()

    def get_flat_a(self, r: int) -> List:
        return [self.a_flat[(r, j)] for j in range(self.n)]

    def get_flat_b(self, r: int) -> List:
        return [self.b_flat[(r, j)] for j in range(self.n)]

    def get_cell_bits_a(self, r: int, i: int) -> List:
        return [self.a_flat[(r, pos)] for pos in self.cell_bit_positions[i]]

    def get_cell_bits_b(self, r: int, i: int) -> List:
        return [self.b_flat[(r, pos)] for pos in self.cell_bit_positions[i]]

    def add_round_constraints(self):
        self._add_state_variables()

        for r in range(self.R):
            for i in range(self.N):
                a_bits = self.get_cell_bits_a(r, i)
                b_bits = self.get_cell_bits_b(r, i)

                if r == 0:
                    _, w_expr, act = add_sbox_transition_block_packed(
                        self.model,
                        a_bits,
                        b_bits,
                        self.T0_packed,
                        prefix=f"sbox_r{r}_c{i}",
                    )
                    self.model.addConstr(
                        w_expr >= self.wmin0 * act,
                        name=f"sbox_r{r}_c{i}_weight_lb",
                    )
                else:
                    _, w_expr, act = add_sbox_transition_block_packed(
                        self.model,
                        a_bits,
                        b_bits,
                        self.T_packed,
                        prefix=f"sbox_r{r}_c{i}",
                    )
                    self.model.addConstr(
                        w_expr >= self.wmin * act,
                        name=f"sbox_r{r}_c{i}_weight_lb",
                    )

                self.weight_terms.append(w_expr)
                self.sbox_activity[(r, i)] = act

        for r in range(self.R):
            in_bits = self.get_flat_b(r)
            out_bits = self.get_flat_a(r + 1)
            self.linear_layer.apply(self.model, in_bits, out_bits, prefix=f"L_r{r}")
            self.linear_layer.strengthen(self.model, in_bits, out_bits, prefix=f"L_r{r}")

    def add_nonzero_output_constraint(self):
        final_bits = self.get_flat_a(self.R)
        self.model.addConstr(
            gp.quicksum(final_bits) >= 1,
            name="nonzero_final_state",
        )

    def require_nontrivial_round0_activity(self):
        """
        Require at least one genuine non-dummy round-0 transition.

        Nontriviality is imposed through selected active first-layer
        transitions. The additive offset may be zero while the corresponding
        output difference is nonzero, so activity is not defined by a != 0.
        """
        self.model.addConstr(
            gp.quicksum(self.sbox_activity[(0, i)] for i in range(self.N)) >= 1,
            name="nontrivial_round0_activity",
        )

    def fix_input_bit(self, round_idx: int, bit_idx: int, value: int):
        self.model.addConstr(
            self.a_flat[(round_idx, bit_idx)] == value,
            name=f"fix_a_{round_idx}_{bit_idx}",
        )

    def fix_input_cell_value(self, round_idx: int, cell_idx: int, value: int):
        bits = int_to_bits(value, self.m)
        for var, bit in zip(self.get_cell_bits_a(round_idx, cell_idx), bits):
            self.model.addConstr(var == bit)

    def fix_output_bit(self, round_idx: int, bit_idx: int, value: int):
        self.model.addConstr(
            self.b_flat[(round_idx, bit_idx)] == value,
            name=f"fix_b_{round_idx}_{bit_idx}",
        )

    def fix_output_cell_value(self, round_idx: int, cell_idx: int, value: int):
        bits = int_to_bits(value, self.m)
        for var, bit in zip(self.get_cell_bits_b(round_idx, cell_idx), bits):
            self.model.addConstr(var == bit)

    def fix_output_cells_zero_except(self, round_idx: int, keep_cells: List[int]):
        keep = set(keep_cells)
        for i in range(self.N):
            if i not in keep:
                self.fix_output_cell_value(round_idx, i, 0)

    def set_objective_min_weight(self):
        self.model.setObjective(gp.quicksum(self.weight_terms), GRB.MINIMIZE)

    def optimize(self):
        self.model.optimize()

    def get_objective_value(self) -> float:
        return self.model.ObjVal

    def get_cell_value_a(self, r: int, i: int) -> int:
        bits = [round(v.X) for v in self.get_cell_bits_a(r, i)]
        return bits_to_int(bits)

    def get_cell_value_b(self, r: int, i: int) -> int:
        bits = [round(v.X) for v in self.get_cell_bits_b(r, i)]
        return bits_to_int(bits)

    def round0_zero_offset_active_cells(self):
        """Return round-0 cell indices whose active transition has a = 0 and b != 0."""
        a_vals = [self.get_cell_value_a(0, i) for i in range(self.N)]
        b_vals = [self.get_cell_value_b(0, i) for i in range(self.N)]
        return [
            i for i, (a, b) in enumerate(zip(a_vals, b_vals))
            if a == 0 and b != 0
        ]

    def dump_trail(self):
        print("=== Trail summary ===")
        for r in range(self.R):
            a_vals = [self.get_cell_value_a(r, i) for i in range(self.N)]
            b_vals = [self.get_cell_value_b(r, i) for i in range(self.N)]
            print(f"Round {r} input cells : {a_vals}")
            print(f"Round {r} output cells: {b_vals}")
        final_vals = [self.get_cell_value_a(self.R, i) for i in range(self.N)]
        print(f"Final state cells     : {final_vals}")
        zero_offset_cells = self.round0_zero_offset_active_cells()
        print(f"round-0 zero-offset active cells: {zero_offset_cells}")
        if zero_offset_cells:
            print("*** OPTIMUM USES ZERO-OFFSET ACTIVE TRANSITION(S) ***")
        print(f"Objective weight      : {self.get_objective_value()}")


# ============================================================
# 7. KLEIN-specific adapter
# ============================================================

KLEIN_SBOX = [0x7, 0x4, 0xA, 0x9, 0x1, 0xF, 0xB, 0x0,
              0xC, 0x3, 0x2, 0x6, 0x8, 0xE, 0xD, 0x5]


def gf16_mul(a: int, b: int, poly: int = None) -> int:
    """
    GF(16) multiplication with polynomial x^4 + x + 1 = 0x13
    """
    if poly is None:
        poly = int(os.environ.get("INNER_C_POLY", "0x13"), 0)
    a &= 0xF
    b &= 0xF
    res = 0
    for _ in range(4):
        if b & 1:
            res ^= a
        b >>= 1
        a <<= 1
        if a & 0x10:
            a ^= poly
        a &= 0x1F
    return res & 0xF


def klein_cell_bit_positions() -> List[List[int]]:
    """
    KLEIN uses 16 contiguous 4-bit nibbles on a 64-bit state.
    """
    return [[4 * i + k for k in range(4)] for i in range(16)]


def gf256_xtime(x: int) -> int:
    x &= 0xFF
    x <<= 1
    if x & 0x100:
        x ^= 0x11B
    return x & 0xFF


def gf256_mul2(x: int) -> int:
    return gf256_xtime(x)


def gf256_mul3(x: int) -> int:
    return gf256_mul2(x) ^ x


def klein_mixcolumn4(col: List[int]) -> List[int]:
    """
    AES MixColumns on one 4-byte column.
    """
    assert len(col) == 4
    a0, a1, a2, a3 = [x & 0xFF for x in col]
    return [
        gf256_mul2(a0) ^ gf256_mul3(a1) ^ a2 ^ a3,
        a0 ^ gf256_mul2(a1) ^ gf256_mul3(a2) ^ a3,
        a0 ^ a1 ^ gf256_mul2(a2) ^ gf256_mul3(a3),
        gf256_mul3(a0) ^ a1 ^ a2 ^ gf256_mul2(a3),
    ]


def klein_linear_layer_on_int(x: int) -> int:
    """
    Apply KLEIN linear layer to a 64-bit integer state.

    Layout:
      16 nibbles, nibble-major contiguous.
      RotateNibbles = left rotate by 4 nibbles.
      MixNibbles = two parallel AES MixColumns on bytes [0..3] and [4..7].
    """
    x &= (1 << 64) - 1

    # Extract 16 nibbles, high to low
    nibbles = [((x >> (4 * (15 - i))) & 0xF) for i in range(16)]

    # RotateNibbles: left rotate by 4 nibbles
    nibbles = nibbles[4:] + nibbles[:4]

    # Pack as 8 bytes
    bytes_in = [((nibbles[2 * j] << 4) | nibbles[2 * j + 1]) for j in range(8)]

    # MixNibbles on each 4-byte half
    left = klein_mixcolumn4(bytes_in[0:4])
    right = klein_mixcolumn4(bytes_in[4:8])
    bytes_out = left + right

    # Convert back to nibbles
    nibbles_out = []
    for b in bytes_out:
        nibbles_out.append((b >> 4) & 0xF)
        nibbles_out.append(b & 0xF)

    # Pack back to 64-bit integer
    y = 0
    for nib in nibbles_out:
        y = (y << 4) | nib
    return y


def build_klein_linear_matrix() -> List[List[int]]:
    """
    Build the 64x64 binary matrix M such that out = M * in over GF(2),
    matching klein_linear_layer_on_int().
    """
    n = 64
    M = [[0 for _ in range(n)] for _ in range(n)]

    for j in range(n):
        x = 1 << (63 - j)
        y = klein_linear_layer_on_int(x)
        for i in range(n):
            M[i][j] = (y >> (63 - i)) & 1

    return M


# Cache once
_KLEIN_LINEAR_MATRIX = build_klein_linear_matrix()
_KLEIN_LINEAR_SUPPORTS = [
    [k for k, v in enumerate(row) if v]
    for row in _KLEIN_LINEAR_MATRIX
]


class KleinLinearLayer(LinearLayerSpec):
    """
    Exact KLEIN linear layer:
      RotateNibbles (left rotate by 16 bits / 4 nibbles)
      then MixNibbles (two parallel AES MixColumns on 4-byte halves)

    Strengthening added:
      - byte activity variables at MixNibbles input/output
      - branch-number constraints (AES MixColumns branch number = 5)
    """
    def __init__(self):
        self.supports = _KLEIN_LINEAR_SUPPORTS

    def apply(self, model: gp.Model, in_bits: List, out_bits: List, prefix: str):
        for j, supp in enumerate(self.supports):
            add_xor_list(
                model,
                [in_bits[k] for k in supp],
                out_bits[j],
                name=f"{prefix}_row_{j}",
            )

    @staticmethod
    def _byte_bits(bits: List, byte_idx: int) -> List:
        """
        Byte j = bits[8j .. 8j+7]
        """
        base = 8 * byte_idx
        return bits[base:base + 8]

    @staticmethod
    def _rotated_input_byte_bits(in_bits: List, byte_idx_after_rotation: int) -> List:
        """
        KLEIN RotateNibbles = left rotate by 4 nibbles = 2 bytes.

        So after rotation:
            rotated_byte[j] = original_byte[(j+2) mod 8]
        """
        src = (byte_idx_after_rotation + 2) % 8
        base = 8 * src
        return in_bits[base:base + 8]

    def strengthen(self, model: gp.Model, in_bits: List, out_bits: List, prefix: str):
        """
        Add exact redundant constraints based on KLEIN's MixNibbles structure.

        MixNibbles acts on two independent 4-byte halves:
            bytes 0..3 and bytes 4..7
        Each half uses AES MixColumns, whose branch number is 5.

        We define byte activity variables:
          - on the rotated input to MixNibbles
          - on the output of MixNibbles

        Then enforce:
            (# active input bytes in half) + (# active output bytes in half) >= 5
        whenever that half is active.
        """
        # Byte activities at MixNibbles input (after RotateNibbles)
        in_byte_act = []
        out_byte_act = []

        for j in range(8):
            rin_bits = self._rotated_input_byte_bits(in_bits, j)
            rout_bits = self._byte_bits(out_bits, j)

            ain = add_activity_from_bits(model, rin_bits, name=f"{prefix}_in_byte{j}_act")
            aout = add_activity_from_bits(model, rout_bits, name=f"{prefix}_out_byte{j}_act")

            in_byte_act.append(ain)
            out_byte_act.append(aout)

        # Two 4-byte halves / columns
        halves = [
            [0, 1, 2, 3],
            [4, 5, 6, 7],
        ]

        for h, idxs in enumerate(halves):
            col_in_active = model.addVar(vtype=GRB.BINARY, name=f"{prefix}_half{h}_in_active")
            col_out_active = model.addVar(vtype=GRB.BINARY, name=f"{prefix}_half{h}_out_active")

            # exact "any active" definitions
            for j in idxs:
                model.addConstr(in_byte_act[j] <= col_in_active, name=f"{prefix}_half{h}_inub_{j}")
                model.addConstr(out_byte_act[j] <= col_out_active, name=f"{prefix}_half{h}_outub_{j}")

            model.addConstr(
                col_in_active <= gp.quicksum(in_byte_act[j] for j in idxs),
                name=f"{prefix}_half{h}_inlb",
            )
            model.addConstr(
                col_out_active <= gp.quicksum(out_byte_act[j] for j in idxs),
                name=f"{prefix}_half{h}_outlb",
            )

            total_active = (
                gp.quicksum(in_byte_act[j] for j in idxs) +
                gp.quicksum(out_byte_act[j] for j in idxs)
            )

            # AES MixColumns branch number = 5
            model.addConstr(
                total_active >= 5 * col_in_active,
                name=f"{prefix}_half{h}_branch_in",
            )
            model.addConstr(
                total_active >= 5 * col_out_active,
                name=f"{prefix}_half{h}_branch_out",
            )


# Reuse one layer object
_KLEIN_LINEAR_LAYER = KleinLinearLayer()


def build_klein_inner_c_milp(rounds: int, c: int) -> GenericInnerCDifferentialMILP:
    return GenericInnerCDifferentialMILP(
        sbox=KLEIN_SBOX,
        cell_bits=4,
        num_cells=16,
        rounds=rounds,
        cell_mul=gf16_mul,
        c=c,
        linear_layer=_KLEIN_LINEAR_LAYER,
        cell_bit_positions=klein_cell_bit_positions(),
        model_name=f"klein_inner_c_r{rounds}_c{c}",
    )


# ============================================================
# 8. Example run: one chosen c only
# ============================================================

if __name__ == "__main__":
    print(f"INNER_C_POLY = {os.environ.get('INNER_C_POLY', 'default')}")
    ROUNDS = 2

    for CVAL in range(1, 16):
        print("\n" + "=" * 70)
        print(f"Rounds = {ROUNDS}, c = {CVAL}")

        milp = build_klein_inner_c_milp(rounds=ROUNDS, c=CVAL)
        print("c =", milp.c)

        milp.add_round_constraints()
        milp.add_nonzero_output_constraint()
        milp.require_nontrivial_round0_activity()
        milp.set_objective_min_weight()
        milp.optimize()

        if milp.model.Status == GRB.OPTIMAL:
            milp.dump_trail()
        else:
            print("No feasible trail found.")

