"""
Converted from the corresponding Jupyter notebook used in the experiments.
This script is part of the code package for inner c-differential MILP trail search.
No solver license or private credential is included.
"""

import math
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
# 2b. Round-0 chosen-active-cells inner-c model
# ============================================================

def allowed_round0_transitions(cddt: List[List[int]]) -> List[Tuple[int, int]]:
    """
    Round-0 transitions for the chosen-active-cells inner-c model.

    Inactive cells:
        (0,0) only

    Active cells:
        (a,b) with a != 0, b != 0, and cDDT[a][b] > 0
    """
    n = len(cddt)
    out = [(0, 0)]
    for a in range(1, n):
        for b in range(1, n):
            if cddt[a][b] > 0:
                out.append((a, b))
    return out


def weight_table_round0_chosen_active(cddt: List[List[int]], m: int) -> List[List[float]]:
    """
    Round-0 weight table for the chosen-active-cells inner-c model.

    (0,0) has weight 0.
    Active transitions (a,b), a!=0, b!=0, use cDDT weight.
    Everything else is forbidden (+inf).
    """
    n = len(cddt)
    W = [[float("inf") for _ in range(n)] for _ in range(n)]
    W[0][0] = 0.0

    for a in range(1, n):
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

    def forbid_zero_input_state(self):
        init_bits = self.get_flat_a(0)
        self.model.addConstr(
            gp.quicksum(init_bits) >= 1,
            name="nonzero_initial_state",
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

    def dump_trail(self):
        print("=== Trail summary ===")
        for r in range(self.R):
            a_vals = [self.get_cell_value_a(r, i) for i in range(self.N)]
            b_vals = [self.get_cell_value_b(r, i) for i in range(self.N)]
            print(f"Round {r} input cells : {a_vals}")
            print(f"Round {r} output cells: {b_vals}")
        final_vals = [self.get_cell_value_a(self.R, i) for i in range(self.N)]
        print(f"Final state cells     : {final_vals}")
        print(f"Objective weight      : {self.get_objective_value()}")


# ============================================================
# 7. AES-128-specific adapter with branch-number strengthening
# ============================================================

# AES S-box from FIPS 197
AES_SBOX = [
    0x63, 0x7C, 0x77, 0x7B, 0xF2, 0x6B, 0x6F, 0xC5,
    0x30, 0x01, 0x67, 0x2B, 0xFE, 0xD7, 0xAB, 0x76,
    0xCA, 0x82, 0xC9, 0x7D, 0xFA, 0x59, 0x47, 0xF0,
    0xAD, 0xD4, 0xA2, 0xAF, 0x9C, 0xA4, 0x72, 0xC0,
    0xB7, 0xFD, 0x93, 0x26, 0x36, 0x3F, 0xF7, 0xCC,
    0x34, 0xA5, 0xE5, 0xF1, 0x71, 0xD8, 0x31, 0x15,
    0x04, 0xC7, 0x23, 0xC3, 0x18, 0x96, 0x05, 0x9A,
    0x07, 0x12, 0x80, 0xE2, 0xEB, 0x27, 0xB2, 0x75,
    0x09, 0x83, 0x2C, 0x1A, 0x1B, 0x6E, 0x5A, 0xA0,
    0x52, 0x3B, 0xD6, 0xB3, 0x29, 0xE3, 0x2F, 0x84,
    0x53, 0xD1, 0x00, 0xED, 0x20, 0xFC, 0xB1, 0x5B,
    0x6A, 0xCB, 0xBE, 0x39, 0x4A, 0x4C, 0x58, 0xCF,
    0xD0, 0xEF, 0xAA, 0xFB, 0x43, 0x4D, 0x33, 0x85,
    0x45, 0xF9, 0x02, 0x7F, 0x50, 0x3C, 0x9F, 0xA8,
    0x51, 0xA3, 0x40, 0x8F, 0x92, 0x9D, 0x38, 0xF5,
    0xBC, 0xB6, 0xDA, 0x21, 0x10, 0xFF, 0xF3, 0xD2,
    0xCD, 0x0C, 0x13, 0xEC, 0x5F, 0x97, 0x44, 0x17,
    0xC4, 0xA7, 0x7E, 0x3D, 0x64, 0x5D, 0x19, 0x73,
    0x60, 0x81, 0x4F, 0xDC, 0x22, 0x2A, 0x90, 0x88,
    0x46, 0xEE, 0xB8, 0x14, 0xDE, 0x5E, 0x0B, 0xDB,
    0xE0, 0x32, 0x3A, 0x0A, 0x49, 0x06, 0x24, 0x5C,
    0xC2, 0xD3, 0xAC, 0x62, 0x91, 0x95, 0xE4, 0x79,
    0xE7, 0xC8, 0x37, 0x6D, 0x8D, 0xD5, 0x4E, 0xA9,
    0x6C, 0x56, 0xF4, 0xEA, 0x65, 0x7A, 0xAE, 0x08,
    0xBA, 0x78, 0x25, 0x2E, 0x1C, 0xA6, 0xB4, 0xC6,
    0xE8, 0xDD, 0x74, 0x1F, 0x4B, 0xBD, 0x8B, 0x8A,
    0x70, 0x3E, 0xB5, 0x66, 0x48, 0x03, 0xF6, 0x0E,
    0x61, 0x35, 0x57, 0xB9, 0x86, 0xC1, 0x1D, 0x9E,
    0xE1, 0xF8, 0x98, 0x11, 0x69, 0xD9, 0x8E, 0x94,
    0x9B, 0x1E, 0x87, 0xE9, 0xCE, 0x55, 0x28, 0xDF,
    0x8C, 0xA1, 0x89, 0x0D, 0xBF, 0xE6, 0x42, 0x68,
    0x41, 0x99, 0x2D, 0x0F, 0xB0, 0x54, 0xBB, 0x16,
]


def gf256_mul(a: int, b: int, poly: int = 0x11B) -> int:
    """
    GF(2^8) multiplication with AES polynomial x^8 + x^4 + x^3 + x + 1 = 0x11B
    """
    a &= 0xFF
    b &= 0xFF
    res = 0
    for _ in range(8):
        if b & 1:
            res ^= a
        b >>= 1
        a <<= 1
        if a & 0x100:
            a ^= poly
        a &= 0x1FF
    return res & 0xFF


def aes128_cell_bit_positions() -> List[List[int]]:
    """
    AES-128 uses 16 contiguous 8-bit bytes on a 128-bit state.

    We store the 16 bytes in standard AES column-major order:
        [s00, s10, s20, s30, s01, s11, s21, s31, s02, s12, s22, s32, s03, s13, s23, s33]
    """
    return [[8 * i + k for k in range(8)] for i in range(16)]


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


def aes_mixcolumn(col: List[int]) -> List[int]:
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


def aes128_linear_layer_on_int(x: int) -> int:
    """
    Apply AES linear layer:
        ShiftRows, then MixColumns

    State byte order is AES standard column-major:
        bytes = [s00, s10, s20, s30, s01, s11, s21, s31, s02, s12, s22, s32, s03, s13, s23, s33]
    """
    x &= (1 << 128) - 1

    # Extract 16 bytes high to low
    b = [((x >> (8 * (15 - i))) & 0xFF) for i in range(16)]

    # Arrange into 4x4 state: state[row][col]
    state = [[b[4 * col + row] for col in range(4)] for row in range(4)]

    # ShiftRows: row r rotated left by r bytes
    sr = [[state[row][(col + row) % 4] for col in range(4)] for row in range(4)]

    # MixColumns
    out_state = [[0] * 4 for _ in range(4)]
    for col in range(4):
        mc = aes_mixcolumn([sr[row][col] for row in range(4)])
        for row in range(4):
            out_state[row][col] = mc[row]

    # Flatten back to AES column-major byte order
    bytes_out = [out_state[row][col] for col in range(4) for row in range(4)]

    # Pack back to 128-bit integer
    y = 0
    for byte in bytes_out:
        y = (y << 8) | byte
    return y


def build_aes128_linear_matrix() -> List[List[int]]:
    """
    Build the 128x128 binary matrix M such that out = M * in over GF(2),
    matching aes128_linear_layer_on_int().
    """
    n = 128
    M = [[0 for _ in range(n)] for _ in range(n)]

    for j in range(n):
        x = 1 << (127 - j)
        y = aes128_linear_layer_on_int(x)
        for i in range(n):
            M[i][j] = (y >> (127 - i)) & 1

    return M


_AES128_LINEAR_MATRIX = build_aes128_linear_matrix()
_AES128_LINEAR_SUPPORTS = [
    [k for k, v in enumerate(row) if v]
    for row in _AES128_LINEAR_MATRIX
]


class AES128LinearLayer(LinearLayerSpec):
    """
    Exact AES linear layer:
        ShiftRows, then MixColumns

    Strengthening added:
      - byte activity variables at MixColumns input/output
      - branch-number constraints per AES column (branch number = 5)
    """
    def __init__(self):
        self.supports = _AES128_LINEAR_SUPPORTS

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
        base = 8 * byte_idx
        return bits[base:base + 8]

    @staticmethod
    def _shiftrows_src_byte_index(row: int, col_after_sr: int) -> int:
        """
        AES state uses column-major byte order:
            byte index = 4*col + row

        After ShiftRows, row r is rotated left by r positions.
        So the byte at (row, col_after_sr) after ShiftRows comes from:
            (row, (col_after_sr + row) mod 4) before ShiftRows.
        """
        col_before_sr = (col_after_sr + row) % 4
        return 4 * col_before_sr + row

    def strengthen(self, model: gp.Model, in_bits: List, out_bits: List, prefix: str):
        """
        Add exact redundant constraints for AES MixColumns branch number 5.

        We define byte activity variables:
          - at the input of MixColumns (i.e. after ShiftRows)
          - at the output of MixColumns

        For each column:
            (# active input bytes) + (# active output bytes) >= 5
        whenever that column is active.
        """
        # Byte activities at MixColumns input (after ShiftRows)
        mc_in_act = [None] * 16
        mc_out_act = [None] * 16

        for col in range(4):
            for row in range(4):
                dst_idx = 4 * col + row
                src_idx = self._shiftrows_src_byte_index(row, col)

                in_byte_bits = self._byte_bits(in_bits, src_idx)
                out_byte_bits = self._byte_bits(out_bits, dst_idx)

                mc_in_act[dst_idx] = add_activity_from_bits(
                    model, in_byte_bits, name=f"{prefix}_mcin_b{dst_idx}_act"
                )
                mc_out_act[dst_idx] = add_activity_from_bits(
                    model, out_byte_bits, name=f"{prefix}_mcout_b{dst_idx}_act"
                )

        # Branch-number constraints per column
        for col in range(4):
            idxs = [4 * col + row for row in range(4)]

            col_in_active = model.addVar(vtype=GRB.BINARY, name=f"{prefix}_col{col}_in_active")
            col_out_active = model.addVar(vtype=GRB.BINARY, name=f"{prefix}_col{col}_out_active")

            for idx in idxs:
                model.addConstr(mc_in_act[idx] <= col_in_active, name=f"{prefix}_col{col}_inub_{idx}")
                model.addConstr(mc_out_act[idx] <= col_out_active, name=f"{prefix}_col{col}_outub_{idx}")

            model.addConstr(
                col_in_active <= gp.quicksum(mc_in_act[idx] for idx in idxs),
                name=f"{prefix}_col{col}_inlb",
            )
            model.addConstr(
                col_out_active <= gp.quicksum(mc_out_act[idx] for idx in idxs),
                name=f"{prefix}_col{col}_outlb",
            )

            total_active = (
                gp.quicksum(mc_in_act[idx] for idx in idxs) +
                gp.quicksum(mc_out_act[idx] for idx in idxs)
            )

            model.addConstr(
                total_active >= 5 * col_in_active,
                name=f"{prefix}_col{col}_branch_in",
            )
            model.addConstr(
                total_active >= 5 * col_out_active,
                name=f"{prefix}_col{col}_branch_out",
            )


_AES128_LINEAR_LAYER = AES128LinearLayer()


def build_aes128_inner_c_milp(rounds: int, c: int) -> GenericInnerCDifferentialMILP:
    return GenericInnerCDifferentialMILP(
        sbox=AES_SBOX,
        cell_bits=8,
        num_cells=16,
        rounds=rounds,
        cell_mul=gf256_mul,
        c=c,
        linear_layer=_AES128_LINEAR_LAYER,
        cell_bit_positions=aes128_cell_bit_positions(),
        model_name=f"aes128_inner_c_r{rounds}_c{c}",
    )


# ============================================================
# 8. Example run: AES-128
# ============================================================

if __name__ == "__main__":
    ROUNDS = 2

    # start small; do not scan all 1..255 first
    for CVAL in range(1, 30):
        print("\n" + "=" * 70)
        print(f"AES-128: Rounds = {ROUNDS}, c = {CVAL}")

        milp = build_aes128_inner_c_milp(rounds=ROUNDS, c=CVAL)
        print("c =", milp.c)

        milp.add_round_constraints()
        milp.add_nonzero_output_constraint()
        milp.forbid_zero_input_state()
        milp.set_objective_min_weight()
        milp.optimize()

        if milp.model.Status == GRB.OPTIMAL:
            milp.dump_trail()
        else:
            print("No feasible trail found.")
