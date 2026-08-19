#!/usr/bin/env python3
"""Exact projected-boundary MILP core for scalar inner-c trails.

The model is mathematically equivalent to the original pair-generation model
when the entry offsets a_i are unconstrained and the final S-box output is
unconstrained except for the usual nonzero trail condition.

Exact reductions used here:
  * project the free round-0 input offset a out of the MILP;
  * project the unconstrained final-round S-box output b out of the MILP;
  * omit the final invertible linear layer;
  * optionally add exact diffusion/branch-number strengthening;
  * optionally add valid partial-round (Matsui-style) lower bounds.
"""

from __future__ import annotations

import math
import os
from dataclasses import dataclass
from typing import Callable, Dict, Iterable, List, Optional, Sequence, Tuple

import gurobipy as gp
from gurobipy import GRB


INF = float("inf")


def int_to_bits(x: int, m: int) -> List[int]:
    return [(x >> (m - 1 - i)) & 1 for i in range(m)]


def bits_to_int(bits: Sequence[int]) -> int:
    x = 0
    for b in bits:
        x = (x << 1) | int(b)
    return x


def cells_to_int(cells: Sequence[int], m: int = 4) -> int:
    x = 0
    mask = (1 << m) - 1
    for v in cells:
        x = (x << m) | (int(v) & mask)
    return x


def int_to_cells(x: int, n_cells: int, m: int = 4) -> List[int]:
    mask = (1 << m) - 1
    return [
        (x >> (m * (n_cells - 1 - i))) & mask
        for i in range(n_cells)
    ]


def build_ddt(sbox: Sequence[int], m: int) -> List[List[int]]:
    n = 1 << m
    ddt = [[0] * n for _ in range(n)]
    for a in range(n):
        for x in range(n):
            b = sbox[x ^ a] ^ sbox[x]
            ddt[a][b] += 1
    return ddt


def build_inner_cddt(
    sbox: Sequence[int],
    m: int,
    c: int,
    mul: Callable[[int, int], int],
) -> List[List[int]]:
    n = 1 << m
    tab = [[0] * n for _ in range(n)]
    for a in range(n):
        for x in range(n):
            xp = mul(c, x) ^ a
            b = sbox[xp] ^ sbox[x]
            tab[a][b] += 1
    return tab


def w_from_count(cnt: int, m: int) -> float:
    if cnt <= 0:
        return INF
    return m - math.log2(cnt)


@dataclass(frozen=True)
class FirstProjection:
    costs: Tuple[float, ...]
    max_counts: Tuple[int, ...]
    argmax_a: Tuple[Tuple[int, ...], ...]

    @property
    def profile(self) -> Tuple[int, ...]:
        # b=0 is the separate inactive identity choice and is excluded.
        return self.max_counts[1:]


@dataclass(frozen=True)
class TerminalProjection:
    costs: Tuple[float, ...]
    max_counts: Tuple[int, ...]
    argmax_b: Tuple[Tuple[int, ...], ...]


def project_first_layer(cddt: Sequence[Sequence[int]], m: int) -> FirstProjection:
    """Project free round-0 a out exactly.

    b=0 is the separate inactive identity choice with cost 0.
    For b!=0, retain max_a IDDT_c[a][b].
    """
    n = 1 << m
    costs = [INF] * n
    max_counts = [0] * n
    argmax_a: List[Tuple[int, ...]] = [tuple() for _ in range(n)]

    costs[0] = 0.0
    max_counts[0] = n  # bookkeeping only; not a genuine IDDT transition.
    argmax_a[0] = tuple()

    for b in range(1, n):
        mx = max(cddt[a][b] for a in range(n))
        if mx > 0:
            args = tuple(a for a in range(n) if cddt[a][b] == mx)
            max_counts[b] = mx
            argmax_a[b] = args
            costs[b] = w_from_count(mx, m)

    return FirstProjection(tuple(costs), tuple(max_counts), tuple(argmax_a))


def project_terminal_layer(ddt: Sequence[Sequence[int]], m: int) -> TerminalProjection:
    """Project the unconstrained last S-box output b out exactly."""
    n = 1 << m
    costs = [INF] * n
    max_counts = [0] * n
    argmax_b: List[Tuple[int, ...]] = [tuple() for _ in range(n)]

    for a in range(n):
        mx = max(ddt[a])
        if mx > 0:
            args = tuple(b for b in range(n) if ddt[a][b] == mx)
            max_counts[a] = mx
            argmax_b[a] = args
            costs[a] = w_from_count(mx, m)

    return TerminalProjection(tuple(costs), tuple(max_counts), tuple(argmax_b))


def pack_ddt_transitions(ddt: Sequence[Sequence[int]], m: int) -> List[dict]:
    n = 1 << m
    bits = [int_to_bits(x, m) for x in range(n)]
    out: List[dict] = []
    for a in range(n):
        for b in range(n):
            cnt = int(ddt[a][b])
            if cnt > 0:
                out.append({
                    "a": a,
                    "b": b,
                    "abits": bits[a],
                    "bbits": bits[b],
                    "count": cnt,
                    "w": w_from_count(cnt, m),
                })
    return out


def add_xor2(model: gp.Model, x, y, z, name: str) -> None:
    u = model.addVar(vtype=GRB.BINARY, name=f"{name}_aux")
    model.addConstr(z == x + y - 2 * u, name=name)


def add_xor_list(
    model: gp.Model,
    xs: Sequence,
    z,
    name: str,
    encoding: str = "chain",
) -> None:
    """Exact XOR. `chain` is the original extended formulation.

    `parity` uses one bounded integer parity variable and is often much
    smaller, especially for KLEIN.  Both encodings are exact.
    """
    xs = list(xs)
    if not xs:
        model.addConstr(z == 0, name=name)
        return
    if len(xs) == 1:
        model.addConstr(z == xs[0], name=name)
        return

    if encoding == "parity":
        ub = len(xs) // 2
        vtype = GRB.BINARY if ub <= 1 else GRB.INTEGER
        q = model.addVar(vtype=vtype, lb=0, ub=ub, name=f"{name}_parity")
        model.addConstr(gp.quicksum(xs) - z == 2 * q, name=name)
        return

    if encoding != "chain":
        raise ValueError(f"unknown XOR encoding: {encoding}")

    prev = xs[0]
    for i in range(1, len(xs) - 1):
        tmp = model.addVar(vtype=GRB.BINARY, name=f"{name}_tmp_{i}")
        add_xor2(model, prev, xs[i], tmp, name=f"{name}_xor_{i}")
        prev = tmp
    add_xor2(model, prev, xs[-1], z, name=f"{name}_last")


def add_or2(model: gp.Model, x, y, name: str):
    z = model.addVar(vtype=GRB.BINARY, name=name)
    model.addConstr(z >= x, name=f"{name}_ge0")
    model.addConstr(z >= y, name=f"{name}_ge1")
    model.addConstr(z <= x + y, name=f"{name}_le")
    return z


def add_value_cost_block(
    model: gp.Model,
    bits: Sequence,
    costs: Sequence[float],
    prefix: str,
):
    """Select one cell value, link its bits, and attach its local cost."""
    m = len(bits)
    n = 1 << m
    allowed = [v for v in range(n) if math.isfinite(costs[v])]
    selectors = {
        v: model.addVar(vtype=GRB.BINARY, name=f"{prefix}_v_{v}")
        for v in allowed
    }
    model.addConstr(gp.quicksum(selectors.values()) == 1, name=f"{prefix}_one")

    enc = [int_to_bits(v, m) for v in range(n)]
    for k in range(m):
        model.addConstr(
            bits[k] == gp.quicksum(enc[v][k] * selectors[v] for v in allowed),
            name=f"{prefix}_bit_{k}",
        )

    act = model.addVar(vtype=GRB.BINARY, name=f"{prefix}_act")
    model.addConstr(
        act == gp.quicksum(selectors[v] for v in allowed if v != 0),
        name=f"{prefix}_act_def",
    )

    w = gp.quicksum(float(costs[v]) * selectors[v] for v in allowed)
    return selectors, w, act


def add_transition_block(
    model: gp.Model,
    a_bits: Sequence,
    b_bits: Sequence,
    packed: Sequence[dict],
    prefix: str,
):
    m = len(a_bits)
    t = {
        (tr["a"], tr["b"]): model.addVar(
            vtype=GRB.BINARY,
            name=f"{prefix}_t_{tr['a']}_{tr['b']}",
        )
        for tr in packed
    }
    model.addConstr(
        gp.quicksum(t[(tr["a"], tr["b"])] for tr in packed) == 1,
        name=f"{prefix}_one",
    )
    for k in range(m):
        model.addConstr(
            a_bits[k] == gp.quicksum(
                tr["abits"][k] * t[(tr["a"], tr["b"])] for tr in packed
            ),
            name=f"{prefix}_a_{k}",
        )
        model.addConstr(
            b_bits[k] == gp.quicksum(
                tr["bbits"][k] * t[(tr["a"], tr["b"])] for tr in packed
            ),
            name=f"{prefix}_b_{k}",
        )
    act = model.addVar(vtype=GRB.BINARY, name=f"{prefix}_act")
    model.addConstr(
        act == gp.quicksum(
            t[(tr["a"], tr["b"])]
            for tr in packed
            if not (tr["a"] == 0 and tr["b"] == 0)
        ),
        name=f"{prefix}_act_def",
    )
    w = gp.quicksum(tr["w"] * t[(tr["a"], tr["b"])] for tr in packed)
    return t, w, act


class ActivityAwareLinearLayer:
    def apply(self, model: gp.Model, in_bits: Sequence, out_bits: Sequence, prefix: str, xor_encoding: str):
        raise NotImplementedError

    def strengthen_activities(
        self,
        model: gp.Model,
        in_cell_act: Sequence,
        out_cell_act: Sequence,
        prefix: str,
    ) -> None:
        return


@dataclass
class FastTrailSolution:
    objective: float
    recomputed_weight: float
    round0_a: List[int]
    round0_b: List[int]
    middle: Dict[int, Tuple[List[int], List[int]]]
    final_a: List[int]
    final_b: List[int]
    round0_requires_a0: List[int]
    round0_a0_is_argmax: List[int]
    warm_start: dict


class FastProjectedTrailMILP:
    """Exact projected-boundary MILP for R >= 2 S-box layers."""

    def __init__(
        self,
        *,
        sbox: Sequence[int],
        m: int,
        n_cells: int,
        rounds: int,
        c: int,
        mul: Callable[[int, int], int],
        linear_layer: ActivityAwareLinearLayer,
        xor_encoding: str = "chain",
        model_name: str = "fast_projected_innerc",
        segment_bounds: Optional[Dict[Tuple[int, int], float]] = None,
        linear_int_fn: Optional[Callable[[int], int]] = None,
    ):
        if rounds < 2:
            raise ValueError("projected-boundary engine requires at least 2 rounds")
        self.sbox = list(sbox)
        self.m = m
        self.N = n_cells
        self.R = rounds
        self.n = m * n_cells
        self.c = c
        self.mul = mul
        self.linear_layer = linear_layer
        self.xor_encoding = xor_encoding
        self.segment_bounds = dict(segment_bounds or {})
        self.linear_int_fn = linear_int_fn

        self.ddt = build_ddt(self.sbox, self.m)
        self.cddt = build_inner_cddt(self.sbox, self.m, self.c, self.mul)
        self.first = project_first_layer(self.cddt, self.m)
        self.terminal = project_terminal_layer(self.ddt, self.m)
        self.middle_packed = pack_ddt_transitions(self.ddt, self.m)

        self.model = gp.Model(model_name)
        self._configure_model_from_env()

        # State bits.  There is no a_0, no b_{R-1}, and no a_R.
        self.a: Dict[Tuple[int, int], gp.Var] = {}
        self.b: Dict[Tuple[int, int], gp.Var] = {}
        self.round_weight: Dict[int, gp.LinExpr] = {}
        self.round_act: Dict[int, List[gp.Var]] = {}
        self.first_selectors: Dict[int, dict] = {}
        self.middle_selectors: Dict[Tuple[int, int], dict] = {}
        self.final_selectors: Dict[int, dict] = {}

        self._build()

    def _configure_model_from_env(self) -> None:
        p = self.model.Params
        p.OutputFlag = int(os.environ.get("GUROBI_OUTPUT", "1"))
        p.MIPGap = float(os.environ.get("GUROBI_MIP_GAP", "0"))
        if os.environ.get("GUROBI_THREADS"):
            p.Threads = int(os.environ["GUROBI_THREADS"])
        if os.environ.get("GUROBI_TIME_LIMIT"):
            p.TimeLimit = float(os.environ["GUROBI_TIME_LIMIT"])
        if os.environ.get("GUROBI_WORK_LIMIT"):
            p.WorkLimit = float(os.environ["GUROBI_WORK_LIMIT"])
        if os.environ.get("GUROBI_MIPFOCUS"):
            p.MIPFocus = int(os.environ["GUROBI_MIPFOCUS"])
        if os.environ.get("GUROBI_NODEFILE_START"):
            p.NodefileStart = float(os.environ["GUROBI_NODEFILE_START"])
        if os.environ.get("GUROBI_NODEFILE_DIR"):
            p.NodefileDir = os.environ["GUROBI_NODEFILE_DIR"]
        if os.environ.get("GUROBI_LOGFILE"):
            p.LogFile = os.environ["GUROBI_LOGFILE"]

    def _new_state_bits(self, kind: str, r: int) -> None:
        d = self.a if kind == "a" else self.b
        for j in range(self.n):
            d[(r, j)] = self.model.addVar(vtype=GRB.BINARY, name=f"{kind}_{r}_{j}")

    def flat_a(self, r: int) -> List[gp.Var]:
        return [self.a[(r, j)] for j in range(self.n)]

    def flat_b(self, r: int) -> List[gp.Var]:
        return [self.b[(r, j)] for j in range(self.n)]

    def cell_a(self, r: int, i: int) -> List[gp.Var]:
        return [self.a[(r, self.m * i + k)] for k in range(self.m)]

    def cell_b(self, r: int, i: int) -> List[gp.Var]:
        return [self.b[(r, self.m * i + k)] for k in range(self.m)]

    def _build(self) -> None:
        self._new_state_bits("b", 0)
        for r in range(1, self.R - 1):
            self._new_state_bits("a", r)
            self._new_state_bits("b", r)
        self._new_state_bits("a", self.R - 1)
        self.model.update()

        # Round 0: choose b only; a is projected out.
        w0 = []
        a0 = []
        for i in range(self.N):
            sel, w, act = add_value_cost_block(
                self.model,
                self.cell_b(0, i),
                self.first.costs,
                prefix=f"r0_c{i}",
            )
            self.first_selectors[i] = sel
            w0.append(w)
            a0.append(act)
        self.round_weight[0] = gp.quicksum(w0)
        self.round_act[0] = a0

        # Middle ordinary DDT rounds.
        for r in range(1, self.R - 1):
            wr = []
            ar = []
            for i in range(self.N):
                sel, w, act = add_transition_block(
                    self.model,
                    self.cell_a(r, i),
                    self.cell_b(r, i),
                    self.middle_packed,
                    prefix=f"r{r}_c{i}",
                )
                self.middle_selectors[(r, i)] = sel
                wr.append(w)
                ar.append(act)
            self.round_weight[r] = gp.quicksum(wr)
            self.round_act[r] = ar

        # Last S-box round: choose only its input a; b is projected out.
        rf = self.R - 1
        wf = []
        af = []
        for i in range(self.N):
            sel, w, act = add_value_cost_block(
                self.model,
                self.cell_a(rf, i),
                self.terminal.costs,
                prefix=f"r{rf}_terminal_c{i}",
            )
            self.final_selectors[i] = sel
            wf.append(w)
            af.append(act)
        self.round_weight[rf] = gp.quicksum(wf)
        self.round_act[rf] = af

        # Exact linear layers only between S-box layers.  No final L is needed.
        for r in range(self.R - 1):
            self.linear_layer.apply(
                self.model,
                self.flat_b(r),
                self.flat_a(r + 1),
                prefix=f"L_r{r}",
                xor_encoding=self.xor_encoding,
            )
            self.linear_layer.strengthen_activities(
                self.model,
                self.round_act[r],
                self.round_act[r + 1],
                prefix=f"L_r{r}",
            )

        # Nontrivial pair/trail condition.
        self.model.addConstr(
            gp.quicksum(self.round_act[0]) >= 1,
            name="nontrivial_round0",
        )

        # Valid partial-round lower bounds.
        for (start, length), lb in sorted(self.segment_bounds.items()):
            if start < 0 or length <= 0 or start + length > self.R:
                raise ValueError(f"invalid segment bound {(start, length)}")
            expr = gp.quicksum(self.round_weight[r] for r in range(start, start + length))
            self.model.addConstr(expr >= float(lb), name=f"segment_lb_{start}_{length}")

        self.model.setObjective(
            gp.quicksum(self.round_weight[r] for r in range(self.R)),
            GRB.MINIMIZE,
        )

    def apply_warm_start(self, warm: Optional[dict]) -> None:
        if not warm:
            return
        try:
            first_b = warm["first_b"]
            for i, v in enumerate(first_b):
                if v in self.first_selectors[i]:
                    for x, q in self.first_selectors[i].items():
                        q.Start = 1.0 if x == v else 0.0
            for r_s, pairs in warm.get("middle", {}).items():
                r = int(r_s)
                for i, (a, b) in enumerate(pairs):
                    sel = self.middle_selectors.get((r, i), {})
                    for key, q in sel.items():
                        q.Start = 1.0 if key == (a, b) else 0.0
            for i, v in enumerate(warm["final_a"]):
                if v in self.final_selectors[i]:
                    for x, q in self.final_selectors[i].items():
                        q.Start = 1.0 if x == v else 0.0
        except Exception:
            # A warm start is optional; never let malformed warm data affect exactness.
            return

    def optimize(self) -> None:
        self.model.optimize()

    def _selected_value(self, selectors: Dict[int, gp.Var]) -> int:
        return max(selectors, key=lambda v: selectors[v].X)

    def _selected_transition(self, selectors: Dict[Tuple[int, int], gp.Var]) -> Tuple[int, int]:
        return max(selectors, key=lambda ab: selectors[ab].X)

    def extract_solution(self) -> FastTrailSolution:
        if self.model.SolCount <= 0:
            raise RuntimeError("no incumbent solution")

        round0_b = [self._selected_value(self.first_selectors[i]) for i in range(self.N)]
        round0_a: List[int] = []
        requires_a0: List[int] = []
        a0_is_argmax: List[int] = []
        first_counts: List[int] = []

        for i, b in enumerate(round0_b):
            if b == 0:
                round0_a.append(0)
                first_counts.append(1 << self.m)  # inactive factor 1
                continue
            args = self.first.argmax_a[b]
            if 0 in args:
                a0_is_argmax.append(i)
            nonzero = [a for a in args if a != 0]
            if not nonzero:
                requires_a0.append(i)
                a = 0
            else:
                # Prefer an old-model-compatible representative if tied.
                a = min(nonzero)
            round0_a.append(a)
            first_counts.append(self.first.max_counts[b])

        middle: Dict[int, Tuple[List[int], List[int]]] = {}
        all_counts = [cnt for b, cnt in zip(round0_b, first_counts) if b != 0]
        middle_warm: Dict[str, List[Tuple[int, int]]] = {}
        for r in range(1, self.R - 1):
            aa = []
            bb = []
            pairs = []
            for i in range(self.N):
                a, b = self._selected_transition(self.middle_selectors[(r, i)])
                aa.append(a)
                bb.append(b)
                pairs.append((a, b))
                if not (a == 0 and b == 0):
                    all_counts.append(self.ddt[a][b])
            middle[r] = (aa, bb)
            middle_warm[str(r)] = pairs

        rf = self.R - 1
        final_a = [self._selected_value(self.final_selectors[i]) for i in range(self.N)]
        final_b = []
        for a in final_a:
            args = self.terminal.argmax_b[a]
            b = min(args)
            final_b.append(b)
            if a != 0:
                all_counts.append(self.terminal.max_counts[a])

        recomputed = sum(w_from_count(cnt, self.m) for cnt in all_counts)
        warm = {
            "first_b": round0_b,
            "middle": middle_warm,
            "final_a": final_a,
        }

        return FastTrailSolution(
            objective=float(self.model.ObjVal),
            recomputed_weight=recomputed,
            round0_a=round0_a,
            round0_b=round0_b,
            middle=middle,
            final_a=final_a,
            final_b=final_b,
            round0_requires_a0=requires_a0,
            round0_a0_is_argmax=a0_is_argmax,
            warm_start=warm,
        )

    def dump_solution(self) -> FastTrailSolution:
        sol = self.extract_solution()
        print("=== FAST EXACT reconstructed trail ===")
        print(f"Round 0 input cells  a: {sol.round0_a}")
        print(f"Round 0 output cells b: {sol.round0_b}")
        for r in range(1, self.R - 1):
            aa, bb = sol.middle[r]
            print(f"Round {r} input cells  a: {aa}")
            print(f"Round {r} output cells b: {bb}")
        print(f"Round {self.R-1} input cells  a: {sol.final_a}")
        print(f"Round {self.R-1} output cells b (argmax representative): {sol.final_b}")
        if self.linear_int_fn is not None:
            y = self.linear_int_fn(cells_to_int(sol.final_b, self.m))
            print(f"Final state after omitted invertible L (reconstructed): {int_to_cells(y, self.N, self.m)}")
        print(f"round-0 cells where a=0 is an argmax: {sol.round0_a0_is_argmax}")
        print(f"round-0 cells REQUIRING a=0 for projected local optimum: {sol.round0_requires_a0}")
        print(f"Objective weight      : {sol.objective:.15f}")
        print(f"Recomputed count weight: {sol.recomputed_weight:.15f}")
        print(f"Status                : {self.model.Status}")
        if self.model.Status == GRB.OPTIMAL:
            print(f"Best bound            : {self.model.ObjBound:.15f}")
            print(f"MIP gap               : {self.model.MIPGap:.12g}")
        return sol


def profile_groups(
    *,
    sbox: Sequence[int],
    m: int,
    mul_factory: Callable[[int], Callable[[int, int], int]],
    polynomials: Iterable[int],
) -> Dict[Tuple[int, ...], List[Tuple[int, int]]]:
    """Group (poly,c) pairs that induce identical projected first-layer costs."""
    groups: Dict[Tuple[int, ...], List[Tuple[int, int]]] = {}
    for poly in polynomials:
        mul = mul_factory(poly)
        for c in range(1, 1 << m):
            cddt = build_inner_cddt(sbox, m, c, mul)
            prof = project_first_layer(cddt, m).profile
            groups.setdefault(prof, []).append((poly, c))
    return groups
