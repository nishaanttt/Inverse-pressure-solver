from __future__ import annotations

import argparse
import json
import math
import sys
from collections import defaultdict, deque
from dataclasses import dataclass, field
from html import escape
from pathlib import Path
from typing import Callable, Dict, Iterable, List, Optional, Sequence, Tuple

import numpy as np


G = 9.80665
HW_EXPONENT = 1.852
HW_DIAMETER_EXPONENT = 4.871
FT_TO_M = 0.3048
IN_TO_M = 0.0254
PSI_PER_FT_WATER = 0.433527504001


FLOW_FACTORS_TO_M3S = {
    "CFS": 0.028316846592,
    "GPM": 0.003785411784 / 60.0,
    "MGD": 1_000_000.0 * 0.003785411784 / 86400.0,
    "IMGD": 1_000_000.0 * 0.00454609 / 86400.0,
    "AFD": 1233.48183754752 / 86400.0,
    "LPS": 0.001,
    "LPM": 0.001 / 60.0,
    "MLD": 1000.0 / 86400.0,
    "CMH": 1.0 / 3600.0,
    "CMD": 1.0 / 86400.0,
}

US_FLOW_UNITS = {"CFS", "GPM", "MGD", "IMGD", "AFD"}


@dataclass
class Node:
    node_id: str
    kind: str
    elevation_m: float = 0.0
    demand_m3s: float = 0.0
    base_head_m: Optional[float] = None
    demand_pattern: Optional[str] = None
    x: Optional[float] = None
    y: Optional[float] = None


@dataclass
class Pipe:
    link_id: str
    node1: str
    node2: str
    length_m: float
    diameter_m: float
    roughness: float
    minor_loss: float = 0.0
    status: str = "OPEN"


@dataclass
class Pump:
    link_id: str
    node1: str
    node2: str
    curve_id: str
    status: str = "OPEN"


@dataclass
class Link:
    link_id: str
    node1: str
    node2: str
    kind: str
    pipe: Optional[Pipe] = None
    pump: Optional[Pump] = None


@dataclass
class Curve:
    curve_id: str
    points: List[Tuple[float, float]] = field(default_factory=list)


@dataclass
class EpanetNetwork:
    nodes: Dict[str, Node]
    pipes: Dict[str, Pipe]
    pumps: Dict[str, Pump]
    curves: Dict[str, Curve]
    link_vertices: Dict[str, List[Tuple[float, float]]]
    options: Dict[str, str]
    patterns: Dict[str, List[float]]
    flow_units: str
    headloss: str
    is_us_customary: bool

    @property
    def head_unit_label(self) -> str:
        return "ft" if self.is_us_customary else "m"

    @property
    def pressure_head_unit_label(self) -> str:
        return self.head_unit_label

    def head_to_native(self, value_m: float) -> float:
        return value_m / FT_TO_M if self.is_us_customary else value_m

    def native_head_to_m(self, value: float) -> float:
        return value * FT_TO_M if self.is_us_customary else value

    def pressure_head_to_psi(self, value_m: float) -> float:
        return value_m / FT_TO_M * PSI_PER_FT_WATER

    def source_ids(self) -> List[str]:
        return [
            node_id
            for node_id, node in self.nodes.items()
            if node.kind in {"reservoir", "tank"}
        ]

    def active_links(self) -> List[Link]:
        links: List[Link] = []
        for pipe in self.pipes.values():
            if pipe.status.upper() != "CLOSED":
                links.append(Link(pipe.link_id, pipe.node1, pipe.node2, "pipe", pipe=pipe))
        for pump in self.pumps.values():
            if pump.status.upper() != "CLOSED":
                links.append(Link(pump.link_id, pump.node1, pump.node2, "pump", pump=pump))
        return links


@dataclass
class HydraulicSolution:
    converged: bool
    iterations: int
    residual_norm: float
    heads_m: Dict[str, float]
    flows_m3s: Dict[str, float]
    pressures_m: Dict[str, float]
    min_pressure_m: float
    min_pressure_node: Optional[str]


@dataclass
class InverseResult:
    feasible: bool
    mode: str
    minimum_value_m: float
    minimum_value_native: float
    minimum_value_psi: float
    source_heads_m: Dict[str, float]
    controlling_node: Optional[str]
    controlling_pressure_m: float
    iterations: int
    solution: Optional[HydraulicSolution]


@dataclass(frozen=True)
class GraphEdge:
    neighbor: str
    link_id: str
    kind: str


@dataclass
class GraphArtifacts:
    node_order: List[str]
    adjacency_list: Dict[str, List[GraphEdge]]
    adjacency_matrix: List[List[int]]
    bfs_order: List[str]
    dfs_components: List[List[str]]
    loops: List[Dict[str, List[str]]]


@dataclass
class BinarySearchResult:
    value_m: float
    solution: Optional[HydraulicSolution]
    iterations: int


def strip_comment(line: str) -> str:
    return line.split(";", 1)[0].strip()


def tokenize(line: str) -> List[str]:
    return strip_comment(line).split()


def parse_float(value: str) -> float:
    return float(value)


def parse_inp(path: Path, pattern_step: Optional[int] = None) -> EpanetNetwork:
    raw_sections: Dict[str, List[List[str]]] = defaultdict(list)
    current_section: Optional[str] = None

    with path.open("r", encoding="utf-8", errors="replace") as handle:
        for raw_line in handle:
            line = raw_line.strip()
            if not line:
                continue
            if line.startswith("[") and line.endswith("]"):
                current_section = line.strip("[]").upper()
                continue
            if current_section is None:
                continue
            parts = tokenize(raw_line)
            if parts:
                raw_sections[current_section].append(parts)

    options = parse_options(raw_sections.get("OPTIONS", []))
    flow_units = options.get("UNITS", "GPM").upper()
    if flow_units not in FLOW_FACTORS_TO_M3S:
        raise ValueError(f"Unsupported EPANET flow units: {flow_units}")

    is_us_customary = flow_units in US_FLOW_UNITS
    flow_factor = FLOW_FACTORS_TO_M3S[flow_units]
    length_factor = FT_TO_M if is_us_customary else 1.0
    diameter_factor = IN_TO_M if is_us_customary else 0.001
    head_factor = FT_TO_M if is_us_customary else 1.0

    patterns = parse_patterns(raw_sections.get("PATTERNS", []))
    default_pattern = options.get("PATTERN")
    demand_multiplier = float(options.get("DEMAND MULTIPLIER", "1.0"))

    nodes: Dict[str, Node] = {}
    for parts in raw_sections.get("JUNCTIONS", []):
        if len(parts) < 2:
            continue
        node_id = parts[0]
        elevation_m = parse_float(parts[1]) * head_factor
        base_demand = parse_float(parts[2]) if len(parts) >= 3 else 0.0
        pattern_id = parts[3] if len(parts) >= 4 else None
        demand_multiplier_at_step = 1.0
        if pattern_step is not None:
            demand_multiplier_at_step = pattern_value(
                patterns, pattern_id or default_pattern, pattern_step
            )
        demand_m3s = base_demand * demand_multiplier * demand_multiplier_at_step * flow_factor
        nodes[node_id] = Node(
            node_id=node_id,
            kind="junction",
            elevation_m=elevation_m,
            demand_m3s=demand_m3s,
            demand_pattern=pattern_id,
        )

    for parts in raw_sections.get("RESERVOIRS", []):
        if len(parts) < 2:
            continue
        node_id = parts[0]
        head_m = parse_float(parts[1]) * head_factor
        nodes[node_id] = Node(
            node_id=node_id,
            kind="reservoir",
            elevation_m=0.0,
            demand_m3s=0.0,
            base_head_m=head_m,
        )

    for parts in raw_sections.get("TANKS", []):
        if len(parts) < 3:
            continue
        node_id = parts[0]
        elevation_m = parse_float(parts[1]) * head_factor
        init_level_m = parse_float(parts[2]) * head_factor
        nodes[node_id] = Node(
            node_id=node_id,
            kind="tank",
            elevation_m=elevation_m,
            demand_m3s=0.0,
            base_head_m=elevation_m + init_level_m,
        )

    pipes: Dict[str, Pipe] = {}
    for parts in raw_sections.get("PIPES", []):
        if len(parts) < 7:
            continue
        link_id, node1, node2 = parts[0], parts[1], parts[2]
        pipes[link_id] = Pipe(
            link_id=link_id,
            node1=node1,
            node2=node2,
            length_m=parse_float(parts[3]) * length_factor,
            diameter_m=parse_float(parts[4]) * diameter_factor,
            roughness=parse_float(parts[5]),
            minor_loss=parse_float(parts[6]),
            status=parts[7].upper() if len(parts) >= 8 else "OPEN",
        )
        ensure_node(nodes, node1)
        ensure_node(nodes, node2)

    pumps: Dict[str, Pump] = {}
    for parts in raw_sections.get("PUMPS", []):
        if len(parts) < 5:
            continue
        link_id, node1, node2 = parts[0], parts[1], parts[2]
        if parts[3].upper() != "HEAD":
            raise ValueError(
                f"Pump {link_id} uses unsupported parameter {' '.join(parts[3:])}; "
                "only HEAD curves are supported."
            )
        pumps[link_id] = Pump(
            link_id=link_id,
            node1=node1,
            node2=node2,
            curve_id=parts[4],
        )
        ensure_node(nodes, node1)
        ensure_node(nodes, node2)

    curves = parse_curves(raw_sections.get("CURVES", []), flow_factor, head_factor)
    apply_coordinates(raw_sections.get("COORDINATES", []), nodes)
    link_vertices = parse_link_vertices(raw_sections.get("VERTICES", []))
    apply_status_overrides(raw_sections.get("STATUS", []), pipes, pumps)

    headloss = options.get("HEADLOSS", "H-W").upper()
    if headloss not in {"H-W", "HW"}:
        raise ValueError(
            f"Unsupported headloss model {headloss}; this prototype currently supports Hazen-Williams."
        )

    return EpanetNetwork(
        nodes=nodes,
        pipes=pipes,
        pumps=pumps,
        curves=curves,
        link_vertices=link_vertices,
        options=options,
        patterns=patterns,
        flow_units=flow_units,
        headloss=headloss,
        is_us_customary=is_us_customary,
    )


def parse_options(rows: Iterable[List[str]]) -> Dict[str, str]:
    options: Dict[str, str] = {}
    for parts in rows:
        if len(parts) < 2:
            continue
        if len(parts) >= 3 and " ".join(parts[:2]).upper() in {
            "SPECIFIC GRAVITY",
            "DEMAND MULTIPLIER",
            "EMITTER EXPONENT",
        }:
            key = " ".join(parts[:2]).upper()
            value = " ".join(parts[2:])
        else:
            key = parts[0].upper()
            value = " ".join(parts[1:])
        options[key] = value
    return options


def parse_patterns(rows: Iterable[List[str]]) -> Dict[str, List[float]]:
    patterns: Dict[str, List[float]] = defaultdict(list)
    for parts in rows:
        if len(parts) < 2:
            continue
        pattern_id = parts[0]
        patterns[pattern_id].extend(float(value) for value in parts[1:])
    return dict(patterns)


def parse_curves(
    rows: Iterable[List[str]], flow_factor: float, head_factor: float
) -> Dict[str, Curve]:
    curves: Dict[str, Curve] = {}
    for parts in rows:
        if len(parts) < 3:
            continue
        curve_id = parts[0]
        curve = curves.setdefault(curve_id, Curve(curve_id=curve_id))
        curve.points.append((float(parts[1]) * flow_factor, float(parts[2]) * head_factor))
    for curve in curves.values():
        curve.points.sort(key=lambda pair: pair[0])
    return curves


def apply_coordinates(rows: Iterable[List[str]], nodes: Dict[str, Node]) -> None:
    for parts in rows:
        if len(parts) < 3:
            continue
        node_id = parts[0]
        ensure_node(nodes, node_id)
        nodes[node_id].x = float(parts[1])
        nodes[node_id].y = float(parts[2])


def parse_link_vertices(rows: Iterable[List[str]]) -> Dict[str, List[Tuple[float, float]]]:
    vertices: Dict[str, List[Tuple[float, float]]] = defaultdict(list)
    for parts in rows:
        if len(parts) < 3:
            continue
        vertices[parts[0]].append((float(parts[1]), float(parts[2])))
    return dict(vertices)


def pattern_value(
    patterns: Dict[str, List[float]], pattern_id: Optional[str], pattern_step: int
) -> float:
    if pattern_id is None or pattern_id not in patterns or not patterns[pattern_id]:
        return 1.0
    values = patterns[pattern_id]
    return values[pattern_step % len(values)]


def ensure_node(nodes: Dict[str, Node], node_id: str) -> None:
    if node_id not in nodes:
        nodes[node_id] = Node(node_id=node_id, kind="junction")


def apply_status_overrides(
    rows: Iterable[List[str]], pipes: Dict[str, Pipe], pumps: Dict[str, Pump]
) -> None:
    for parts in rows:
        if len(parts) < 2:
            continue
        link_id = parts[0]
        status = parts[1].upper()
        if link_id in pipes:
            pipes[link_id].status = status
        if link_id in pumps:
            pumps[link_id].status = status


# ---------------------------------------------------------------------------
# DSA SECTION: graph representation, BFS, DFS, loop detection, binary search
# ---------------------------------------------------------------------------
#
# For a DSA course, this is the most important section:
# 1. The pipe network is treated as an undirected graph.
# 2. Nodes/junctions/reservoirs/tanks are graph vertices.
# 3. Pipes and pumps are graph edges.
# 4. Adjacency list is used by BFS/DFS because it is efficient for sparse graphs.
# 5. Adjacency matrix is also built for demonstration and reporting.
# 6. BFS finds all nodes reachable from input stations.
# 7. DFS finds connected components and graph loops/cycles.
# 8. Binary search finds the minimum feasible station pressure.


def build_adjacency_list(links: Sequence[Link]) -> Dict[str, List[GraphEdge]]:
    adjacency: Dict[str, List[GraphEdge]] = defaultdict(list)
    for link in links:
        adjacency[link.node1].append(GraphEdge(link.node2, link.link_id, link.kind))
        adjacency[link.node2].append(GraphEdge(link.node1, link.link_id, link.kind))
    return dict(adjacency)


def build_adjacency_matrix(
    node_ids: Sequence[str], links: Sequence[Link]
) -> Tuple[List[str], List[List[int]]]:
    node_order = sorted(node_ids)
    index = {node_id: idx for idx, node_id in enumerate(node_order)}
    matrix = [[0 for _ in node_order] for _ in node_order]
    for link in links:
        if link.node1 not in index or link.node2 not in index:
            continue
        i = index[link.node1]
        j = index[link.node2]
        matrix[i][j] += 1
        matrix[j][i] += 1
    return node_order, matrix


def bfs_spanning_tree(
    adjacency: Dict[str, List[GraphEdge]], start_nodes: Iterable[str]
) -> Tuple[List[str], Dict[str, str], Dict[str, str]]:
    visited: set[str] = set()
    parent_node: Dict[str, str] = {}
    parent_link: Dict[str, str] = {}
    order: List[str] = []
    queue: deque[str] = deque(start for start in start_nodes if start in adjacency)

    while queue:
        node = queue.popleft()
        if node in visited:
            continue
        visited.add(node)
        order.append(node)
        for edge in adjacency.get(node, []):
            if edge.neighbor in visited or edge.neighbor in parent_node:
                continue
            parent_node[edge.neighbor] = node
            parent_link[edge.neighbor] = edge.link_id
            queue.append(edge.neighbor)
    return order, parent_node, parent_link


def dfs_connected_components(
    adjacency: Dict[str, List[GraphEdge]], node_ids: Sequence[str]
) -> List[List[str]]:
    visited: set[str] = set()
    components: List[List[str]] = []

    def dfs(node: str, component: List[str]) -> None:
        visited.add(node)
        component.append(node)
        for edge in adjacency.get(node, []):
            if edge.neighbor not in visited:
                dfs(edge.neighbor, component)

    for node in sorted(node_ids):
        if node in visited:
            continue
        component: List[str] = []
        dfs(node, component)
        components.append(component)
    return components


def detect_loops_dfs(
    adjacency: Dict[str, List[GraphEdge]], max_loops: int = 25
) -> List[Dict[str, List[str]]]:
    visited: set[str] = set()
    parent_node: Dict[str, str] = {}
    parent_link: Dict[str, str] = {}
    depth: Dict[str, int] = {}
    loops: List[Dict[str, List[str]]] = []
    seen_loop_keys: set[Tuple[str, ...]] = set()

    def path_to_root(node: str) -> Tuple[List[str], List[str]]:
        nodes = [node]
        links: List[str] = []
        current = node
        while current in parent_node:
            links.append(parent_link[current])
            current = parent_node[current]
            nodes.append(current)
        return nodes, links

    def rebuild_cycle(node: str, ancestor: str, closing_link: str) -> Tuple[List[str], List[str]]:
        node_path, node_links = path_to_root(node)
        ancestor_path, ancestor_links = path_to_root(ancestor)
        ancestor_lookup = {value: idx for idx, value in enumerate(ancestor_path)}
        common_node = ancestor
        left_index = 0
        right_index = 0
        for idx, value in enumerate(node_path):
            if value in ancestor_lookup:
                common_node = value
                left_index = idx
                right_index = ancestor_lookup[value]
                break
        cycle_nodes = node_path[: left_index + 1]
        cycle_nodes.extend(reversed(ancestor_path[:right_index]))
        cycle_nodes.append(node)
        cycle_links = node_links[:left_index]
        cycle_links.extend(reversed(ancestor_links[:right_index]))
        cycle_links.append(closing_link)
        if common_node not in cycle_nodes:
            cycle_nodes.append(common_node)
        return cycle_nodes, cycle_links

    def dfs(node: str) -> None:
        visited.add(node)
        if len(loops) >= max_loops:
            return
        for edge in adjacency.get(node, []):
            if edge.link_id == parent_link.get(node):
                continue
            if edge.neighbor not in visited:
                parent_node[edge.neighbor] = node
                parent_link[edge.neighbor] = edge.link_id
                depth[edge.neighbor] = depth[node] + 1
                dfs(edge.neighbor)
            elif depth.get(edge.neighbor, 0) < depth[node]:
                cycle_nodes, cycle_links = rebuild_cycle(node, edge.neighbor, edge.link_id)
                key = tuple(sorted(cycle_links))
                if key not in seen_loop_keys:
                    seen_loop_keys.add(key)
                    loops.append({"nodes": cycle_nodes, "links": cycle_links})
                    if len(loops) >= max_loops:
                        return

    for start in sorted(adjacency):
        if start in visited:
            continue
        depth[start] = 0
        dfs(start)
    return loops


def build_graph_artifacts(
    network: EpanetNetwork, sources: Optional[Sequence[str]] = None
) -> GraphArtifacts:
    links = network.active_links()
    adjacency = build_adjacency_list(links)
    node_order, matrix = build_adjacency_matrix(network.nodes.keys(), links)
    bfs_order, _, _ = bfs_spanning_tree(adjacency, sources or network.source_ids())
    components = dfs_connected_components(adjacency, node_order)
    loops = detect_loops_dfs(adjacency)
    return GraphArtifacts(
        node_order=node_order,
        adjacency_list=adjacency,
        adjacency_matrix=matrix,
        bfs_order=bfs_order,
        dfs_components=components,
        loops=loops,
    )


def binary_search_minimum_feasible(
    low: float,
    high: float,
    tolerance: float,
    max_iter: int,
    evaluate: Callable[[float], Tuple[bool, Optional[HydraulicSolution]]],
    current_best: Optional[HydraulicSolution],
) -> BinarySearchResult:
    iterations = 0
    best_solution = current_best
    while high - low > tolerance and iterations < max_iter:
        mid = (low + high) / 2.0
        feasible, solution = evaluate(mid)
        if feasible:
            high = mid
            best_solution = solution
        else:
            low = mid
        iterations += 1
    return BinarySearchResult(high, best_solution, iterations)


def solve_hydraulics(
    network: EpanetNetwork,
    source_heads_m: Dict[str, float],
    outlet_ids: Optional[Sequence[str]] = None,
    max_iter: int = 80,
    tolerance: float = 1.0e-8,
) -> HydraulicSolution:
    active_links = network.active_links()
    if not active_links:
        raise ValueError("The network has no active links to solve.")

    source_set = set(source_heads_m)
    missing_sources = [node_id for node_id in source_set if node_id not in network.nodes]
    if missing_sources:
        raise ValueError(f"Unknown source node(s): {', '.join(missing_sources)}")

    active_node_ids = active_nodes_connected_to_sources(active_links, source_set)
    if not active_node_ids:
        raise ValueError("No active nodes are connected to the selected source nodes.")
    active_links = [
        link
        for link in active_links
        if link.node1 in active_node_ids and link.node2 in active_node_ids
    ]

    unknown_nodes = sorted(node_id for node_id in active_node_ids if node_id not in source_set)
    unknown_index = {node_id: idx for idx, node_id in enumerate(unknown_nodes)}
    link_index = {link.link_id: idx for idx, link in enumerate(active_links)}
    initial_heads, initial_flows = initial_guess(network, active_links, source_heads_m)

    q = np.array([initial_flows.get(link.link_id, 1.0e-6) for link in active_links], dtype=float)
    h = np.array(
        [
            initial_heads.get(
                node_id,
                np.mean(list(source_heads_m.values())) if source_heads_m else 0.0,
            )
            for node_id in unknown_nodes
        ],
        dtype=float,
    )
    x = np.concatenate([q, h])

    residual_norm = math.inf
    converged = False
    iterations = 0
    for iteration in range(1, max_iter + 1):
        residual, jacobian = residual_and_jacobian(
            network,
            active_links,
            unknown_index,
            source_heads_m,
            unknown_nodes,
            x,
        )
        residual_norm = scaled_residual_norm(residual, len(active_links))
        iterations = iteration
        if residual_norm < tolerance:
            converged = True
            break

        row_scale = build_row_scale(residual, len(active_links))
        scaled_jacobian = jacobian * row_scale[:, None]
        scaled_residual = residual * row_scale
        try:
            step = np.linalg.solve(scaled_jacobian, -scaled_residual)
        except np.linalg.LinAlgError:
            step = np.linalg.lstsq(scaled_jacobian, -scaled_residual, rcond=None)[0]

        step = limit_step(step, len(active_links))
        base_x = x
        base_norm = residual_norm
        accepted = False
        damping = 1.0
        for _ in range(18):
            candidate = base_x + damping * step
            candidate_residual, _ = residual_and_jacobian(
                network,
                active_links,
                unknown_index,
                source_heads_m,
                unknown_nodes,
                candidate,
            )
            candidate_norm = scaled_residual_norm(candidate_residual, len(active_links))
            if math.isfinite(candidate_norm) and candidate_norm < base_norm:
                x = candidate
                accepted = True
                break
            damping *= 0.5
        if not accepted:
            x = base_x + 0.05 * step

    q_final = x[: len(active_links)]
    h_final = x[len(active_links) :]
    heads_m: Dict[str, float] = dict(source_heads_m)
    for node_id, idx in unknown_index.items():
        heads_m[node_id] = float(h_final[idx])

    pressures_m = {
        node_id: heads_m[node_id] - network.nodes[node_id].elevation_m
        for node_id in heads_m
        if node_id in network.nodes
    }
    outlets = outlet_ids or default_outlets(network)
    outlet_pressures = {
        node_id: pressures_m[node_id]
        for node_id in outlets
        if node_id in pressures_m
    }
    if outlet_pressures:
        min_pressure_node = min(outlet_pressures, key=outlet_pressures.get)
        min_pressure_m = outlet_pressures[min_pressure_node]
    else:
        min_pressure_node = None
        min_pressure_m = math.nan

    return HydraulicSolution(
        converged=converged,
        iterations=iterations,
        residual_norm=float(residual_norm),
        heads_m=heads_m,
        flows_m3s={
            link.link_id: float(q_final[link_index[link.link_id]]) for link in active_links
        },
        pressures_m=pressures_m,
        min_pressure_m=float(min_pressure_m),
        min_pressure_node=min_pressure_node,
    )


def active_nodes_connected_to_sources(active_links: Sequence[Link], sources: set[str]) -> set[str]:
    adjacency = build_adjacency_list(active_links)
    bfs_order, _, _ = bfs_spanning_tree(adjacency, sources)
    return set(bfs_order)


def initial_guess(
    network: EpanetNetwork,
    links: Sequence[Link],
    source_heads_m: Dict[str, float],
) -> Tuple[Dict[str, float], Dict[str, float]]:
    adjacency = build_adjacency_list(links)
    link_by_id = {link.link_id: link for link in links}
    order, parent_node, parent_link = bfs_spanning_tree(adjacency, source_heads_m)

    flows: Dict[str, float] = {link.link_id: 1.0e-7 for link in links}
    for node_id, node in network.nodes.items():
        demand = node.demand_m3s
        if demand <= 0.0 or node_id not in parent_node:
            continue
        current = node_id
        while current in parent_node:
            previous = parent_node[current]
            link = link_by_id[parent_link[current]]
            if link.node1 == previous and link.node2 == current:
                flows[link.link_id] += demand
            else:
                flows[link.link_id] -= demand
            current = previous

    heads: Dict[str, float] = dict(source_heads_m)
    for node in order:
        if node not in heads:
            previous = parent_node[node]
            link = link_by_id[parent_link[node]]
            flow = flows[link.link_id]
            delta, _ = link_delta_and_derivative(network, link, flow)
            if link.node1 == previous and link.node2 == node:
                heads[node] = heads[previous] - delta
            else:
                heads[node] = heads[previous] + delta
    return heads, flows


def residual_and_jacobian(
    network: EpanetNetwork,
    links: Sequence[Link],
    unknown_index: Dict[str, int],
    source_heads_m: Dict[str, float],
    unknown_nodes: Sequence[str],
    x: np.ndarray,
) -> Tuple[np.ndarray, np.ndarray]:
    link_count = len(links)
    node_count = len(unknown_nodes)
    residual = np.zeros(link_count + node_count, dtype=float)
    jacobian = np.zeros((link_count + node_count, link_count + node_count), dtype=float)

    def head(node_id: str) -> float:
        if node_id in source_heads_m:
            return source_heads_m[node_id]
        return float(x[link_count + unknown_index[node_id]])

    for e_idx, link in enumerate(links):
        flow = float(x[e_idx])
        delta, derivative = link_delta_and_derivative(network, link, flow)
        residual[e_idx] = head(link.node1) - head(link.node2) - delta
        jacobian[e_idx, e_idx] = -derivative
        if link.node1 in unknown_index:
            jacobian[e_idx, link_count + unknown_index[link.node1]] = 1.0
        if link.node2 in unknown_index:
            jacobian[e_idx, link_count + unknown_index[link.node2]] = -1.0

    for node_id, n_idx in unknown_index.items():
        row = link_count + n_idx
        residual[row] = network.nodes[node_id].demand_m3s
    for e_idx, link in enumerate(links):
        if link.node1 in unknown_index:
            row = link_count + unknown_index[link.node1]
            residual[row] += x[e_idx]
            jacobian[row, e_idx] = 1.0
        if link.node2 in unknown_index:
            row = link_count + unknown_index[link.node2]
            residual[row] -= x[e_idx]
            jacobian[row, e_idx] = -1.0
    return residual, jacobian


def link_delta_and_derivative(
    network: EpanetNetwork, link: Link, flow_m3s: float
) -> Tuple[float, float]:
    if link.kind == "pipe":
        assert link.pipe is not None
        return pipe_delta_and_derivative(link.pipe, flow_m3s)
    assert link.pump is not None
    return pump_delta_and_derivative(network, link.pump, flow_m3s)


def pipe_delta_and_derivative(pipe: Pipe, flow_m3s: float) -> Tuple[float, float]:
    diameter = max(pipe.diameter_m, 1.0e-9)
    roughness = max(pipe.roughness, 1.0e-9)
    abs_q = max(abs(flow_m3s), 1.0e-10)
    resistance = (
        10.67
        * pipe.length_m
        / (roughness**HW_EXPONENT * diameter**HW_DIAMETER_EXPONENT)
    )
    friction = resistance * flow_m3s * abs_q ** (HW_EXPONENT - 1.0)
    d_friction = resistance * HW_EXPONENT * abs_q ** (HW_EXPONENT - 1.0)

    area = math.pi * diameter * diameter / 4.0
    minor_coeff = pipe.minor_loss / (2.0 * G * area * area) if area > 0.0 else 0.0
    minor = minor_coeff * flow_m3s * abs_q
    d_minor = 2.0 * minor_coeff * abs_q
    return friction + minor, d_friction + d_minor


def pump_delta_and_derivative(
    network: EpanetNetwork, pump: Pump, flow_m3s: float
) -> Tuple[float, float]:
    if pump.curve_id not in network.curves:
        raise ValueError(f"Pump {pump.link_id} references missing curve {pump.curve_id}.")
    gain, d_gain = interpolate_curve(network.curves[pump.curve_id], flow_m3s)
    return -gain, -d_gain


def interpolate_curve(curve: Curve, x_value: float) -> Tuple[float, float]:
    points = curve.points
    if not points:
        raise ValueError(f"Curve {curve.curve_id} has no points.")
    if len(points) == 1:
        return points[0][1], 0.0

    if x_value <= points[0][0]:
        x0, y0 = points[0]
        x1, y1 = points[1]
    elif x_value >= points[-1][0]:
        x0, y0 = points[-2]
        x1, y1 = points[-1]
    else:
        x0, y0 = points[0]
        x1, y1 = points[1]
        for left, right in zip(points, points[1:]):
            if left[0] <= x_value <= right[0]:
                x0, y0 = left
                x1, y1 = right
                break
    if abs(x1 - x0) < 1.0e-12:
        return y0, 0.0
    slope = (y1 - y0) / (x1 - x0)
    return y0 + slope * (x_value - x0), slope


def scaled_residual_norm(residual: np.ndarray, link_count: int) -> float:
    if residual.size == 0:
        return 0.0
    energy = residual[:link_count]
    continuity = residual[link_count:]
    energy_norm = float(np.max(np.abs(energy))) if energy.size else 0.0
    continuity_norm = float(np.max(np.abs(continuity))) if continuity.size else 0.0
    return max(energy_norm, continuity_norm * 1000.0)


def build_row_scale(residual: np.ndarray, link_count: int) -> np.ndarray:
    scale = np.ones_like(residual)
    if link_count < residual.size:
        scale[link_count:] = 1000.0
    return scale


def limit_step(step: np.ndarray, link_count: int) -> np.ndarray:
    limited = step.copy()
    if link_count:
        flow_step = limited[:link_count]
        max_flow_step = float(np.max(np.abs(flow_step)))
        if max_flow_step > 0.25:
            limited[:link_count] *= 0.25 / max_flow_step
    if link_count < limited.size:
        head_step = limited[link_count:]
        max_head_step = float(np.max(np.abs(head_step)))
        if max_head_step > 30.0:
            limited[link_count:] *= 30.0 / max_head_step
    return limited


def default_source_heads(network: EpanetNetwork, source_ids: Optional[Sequence[str]]) -> Dict[str, float]:
    ids = list(source_ids) if source_ids else network.source_ids()
    if not ids:
        raise ValueError("No source nodes found. Supply --sources with fixed-head node IDs.")
    heads: Dict[str, float] = {}
    for node_id in ids:
        if node_id not in network.nodes:
            raise ValueError(f"Unknown source node: {node_id}")
        node = network.nodes[node_id]
        if node.base_head_m is None:
            raise ValueError(f"Source node {node_id} has no known base head.")
        heads[node_id] = node.base_head_m
    return heads


def default_outlets(network: EpanetNetwork) -> List[str]:
    outlets = [
        node_id
        for node_id, node in network.nodes.items()
        if node.kind == "junction" and node.demand_m3s > 0.0
    ]
    if outlets:
        return outlets
    return [node_id for node_id, node in network.nodes.items() if node.kind == "junction"]


def source_elevations(
    network: EpanetNetwork, sources: Sequence[str], overrides: Dict[str, float]
) -> Dict[str, float]:
    elevations: Dict[str, float] = {}
    for source in sources:
        if source in overrides:
            elevations[source] = overrides[source]
        else:
            elevations[source] = network.nodes[source].elevation_m
    return elevations


def parse_node_value_pairs(
    values: Sequence[str], network: EpanetNetwork, native_head_units: bool = True
) -> Dict[str, float]:
    parsed: Dict[str, float] = {}
    for value in values:
        if "=" not in value:
            raise ValueError(f"Expected NODE=VALUE pair, got {value!r}.")
        node_id, raw_number = value.split("=", 1)
        number = float(raw_number)
        parsed[node_id] = network.native_head_to_m(number) if native_head_units else number
    return parsed


def inverse_pressure_search(
    network: EpanetNetwork,
    sources: Sequence[str],
    outlets: Sequence[str],
    min_pressure_m: float,
    min_source_pressure_m: float,
    mode: str,
    source_elevation_m: Dict[str, float],
    tolerance_m: float,
    max_bisection_iter: int = 50,
) -> InverseResult:
    sources = list(sources)

    def make_heads(candidate_m: float) -> Dict[str, float]:
        if mode == "station-pressure":
            return {
                source: source_elevation_m[source] + candidate_m
                for source in sources
            }
        if mode == "uplift":
            base_heads = default_source_heads(network, sources)
            return {source: base_heads[source] + candidate_m for source in sources}
        raise ValueError(f"Unknown inverse mode: {mode}")

    def evaluate(candidate_m: float) -> Tuple[bool, Optional[HydraulicSolution]]:
        try:
            solution = solve_hydraulics(
                network,
                make_heads(candidate_m),
                outlet_ids=outlets,
                tolerance=1.0e-7,
            )
        except (ValueError, FloatingPointError, np.linalg.LinAlgError):
            return False, None
        feasible = solution.converged and solution.min_pressure_m >= min_pressure_m
        return feasible, solution

    low = min_source_pressure_m if mode == "station-pressure" else -300.0
    high = max(min_pressure_m + 10.0, 10.0)
    if mode == "uplift":
        base_heads = default_source_heads(network, sources)
        low = max(
            source_elevation_m[source] + min_source_pressure_m - base_heads[source]
            for source in sources
        )
        high = max(0.0, low)
    else:
        high = max(high, low)

    high_feasible, high_solution = evaluate(high)
    expansion_count = 0
    while not high_feasible and expansion_count < 24:
        high = high * 2.0 + 10.0
        high_feasible, high_solution = evaluate(high)
        expansion_count += 1
    if not high_feasible:
        return InverseResult(
            feasible=False,
            mode=mode,
            minimum_value_m=math.nan,
            minimum_value_native=math.nan,
            minimum_value_psi=math.nan,
            source_heads_m={},
            controlling_node=None,
            controlling_pressure_m=math.nan,
            iterations=expansion_count,
            solution=high_solution,
        )

    low_feasible, low_solution = evaluate(low)
    if low_feasible:
        high = low
        high_solution = low_solution

    binary_result = binary_search_minimum_feasible(
        low=low,
        high=high,
        tolerance=tolerance_m,
        max_iter=max_bisection_iter,
        evaluate=evaluate,
        current_best=high_solution,
    )
    high = binary_result.value_m
    high_solution = binary_result.solution
    iterations = binary_result.iterations

    assert high_solution is not None
    source_heads = make_heads(high)
    return InverseResult(
        feasible=True,
        mode=mode,
        minimum_value_m=high,
        minimum_value_native=network.head_to_native(high),
        minimum_value_psi=network.pressure_head_to_psi(high),
        source_heads_m=source_heads,
        controlling_node=high_solution.min_pressure_node,
        controlling_pressure_m=high_solution.min_pressure_m,
        iterations=iterations,
        solution=high_solution,
    )


def summarize_solution(network: EpanetNetwork, solution: HydraulicSolution) -> Dict[str, object]:
    return {
        "converged": solution.converged,
        "iterations": solution.iterations,
        "residual_norm": solution.residual_norm,
        "minimum_outlet_pressure": {
            "node": solution.min_pressure_node,
            "head_m": solution.min_pressure_m,
            f"head_{network.pressure_head_unit_label}": network.head_to_native(
                solution.min_pressure_m
            ),
            "psi": network.pressure_head_to_psi(solution.min_pressure_m),
        },
        "node_pressures": {
            node_id: {
                "head_m": pressure,
                f"head_{network.pressure_head_unit_label}": network.head_to_native(pressure),
                "psi": network.pressure_head_to_psi(pressure),
            }
            for node_id, pressure in sorted(solution.pressures_m.items())
        },
        "link_flows_m3s": dict(sorted(solution.flows_m3s.items())),
    }


def summarize_inverse(network: EpanetNetwork, result: InverseResult) -> Dict[str, object]:
    payload: Dict[str, object] = {
        "feasible": result.feasible,
        "mode": result.mode,
        "iterations": result.iterations,
    }
    if not result.feasible:
        return payload
    payload.update(
        {
            "minimum_value": {
                "head_m": result.minimum_value_m,
                f"head_{network.pressure_head_unit_label}": result.minimum_value_native,
                "psi": result.minimum_value_psi,
            },
            "source_heads": {
                source: {
                    "head_m": head,
                    f"head_{network.head_unit_label}": network.head_to_native(head),
                }
                for source, head in sorted(result.source_heads_m.items())
            },
            "source_pressures": {
                source: {
                    "pressure_head_m": head - network.nodes[source].elevation_m,
                    f"pressure_head_{network.pressure_head_unit_label}": network.head_to_native(
                        head - network.nodes[source].elevation_m
                    ),
                    "psi": network.pressure_head_to_psi(
                        head - network.nodes[source].elevation_m
                    ),
                }
                for source, head in sorted(result.source_heads_m.items())
            },
            "controlling_outlet": {
                "node": result.controlling_node,
                "pressure_head_m": result.controlling_pressure_m,
                f"pressure_head_{network.pressure_head_unit_label}": network.head_to_native(
                    result.controlling_pressure_m
                ),
                "psi": network.pressure_head_to_psi(result.controlling_pressure_m),
            },
        }
    )
    if result.solution is not None:
        payload["hydraulics"] = {
            "converged": result.solution.converged,
            "iterations": result.solution.iterations,
            "residual_norm": result.solution.residual_norm,
        }
    return payload


def summarize_dsa(network: EpanetNetwork, artifacts: GraphArtifacts) -> Dict[str, object]:
    edge_count = len(network.active_links())
    loop_rank = edge_count - len(artifacts.node_order) + len(artifacts.dfs_components)
    return {
        "dsa_used": [
            "graph representation",
            "adjacency list",
            "adjacency matrix",
            "BFS traversal",
            "DFS connected components",
            "DFS loop detection",
            "binary search for minimum feasible pressure",
            "Newton-Raphson nonlinear iteration",
        ],
        "graph_size": {
            "nodes": len(artifacts.node_order),
            "active_edges": edge_count,
            "connected_components": len(artifacts.dfs_components),
            "theoretical_loop_count": loop_rank,
            "loops_listed": len(artifacts.loops),
        },
        "adjacency_list": {
            node: [
                {"neighbor": edge.neighbor, "link": edge.link_id, "type": edge.kind}
                for edge in edges
            ]
            for node, edges in sorted(artifacts.adjacency_list.items())
        },
        "adjacency_matrix_node_order": artifacts.node_order,
        "adjacency_matrix": artifacts.adjacency_matrix,
        "bfs_order_from_sources": artifacts.bfs_order,
        "dfs_components": artifacts.dfs_components,
        "detected_loops": artifacts.loops,
    }


def build_visual_positions(network: EpanetNetwork) -> Dict[str, Tuple[float, float]]:
    positions = {
        node_id: (node.x, node.y)
        for node_id, node in network.nodes.items()
        if node.x is not None and node.y is not None
    }
    positions = {node_id: (float(x), float(y)) for node_id, (x, y) in positions.items()}
    missing = sorted(node_id for node_id in network.nodes if node_id not in positions)
    if not positions:
        all_nodes = sorted(network.nodes)
        radius = max(1.0, len(all_nodes) / 8.0)
        for idx, node_id in enumerate(all_nodes):
            angle = 2.0 * math.pi * idx / max(1, len(all_nodes))
            positions[node_id] = (radius * math.cos(angle), radius * math.sin(angle))
        return positions

    xs = [value[0] for value in positions.values()]
    ys = [value[1] for value in positions.values()]
    center_x = sum(xs) / len(xs)
    center_y = sum(ys) / len(ys)
    span = max(max(xs) - min(xs), max(ys) - min(ys), 1.0)
    radius = span * 0.55
    for idx, node_id in enumerate(missing):
        angle = 2.0 * math.pi * idx / max(1, len(missing))
        positions[node_id] = (
            center_x + radius * math.cos(angle),
            center_y + radius * math.sin(angle),
        )
    return positions


def transform_positions(
    positions: Dict[str, Tuple[float, float]], width: int, height: int, padding: int
) -> Dict[str, Tuple[float, float]]:
    transform = make_svg_transform(positions, width, height, padding)
    return {node_id: transform(x, y) for node_id, (x, y) in positions.items()}


def make_svg_transform(
    positions: Dict[str, Tuple[float, float]], width: int, height: int, padding: int
) -> Callable[[float, float], Tuple[float, float]]:
    xs = [value[0] for value in positions.values()]
    ys = [value[1] for value in positions.values()]
    min_x, max_x = min(xs), max(xs)
    min_y, max_y = min(ys), max(ys)
    span_x = max(max_x - min_x, 1.0)
    span_y = max(max_y - min_y, 1.0)
    scale = min((width - 2 * padding) / span_x, (height - 2 * padding) / span_y)
    x_offset = (width - scale * span_x) / 2.0
    y_offset = (height - scale * span_y) / 2.0

    def transform(x: float, y: float) -> Tuple[float, float]:
        return (
            x_offset + (x - min_x) * scale,
            height - (y_offset + (y - min_y) * scale),
        )

    return transform


def link_svg_points(
    network: EpanetNetwork,
    link: Link,
    raw_positions: Dict[str, Tuple[float, float]],
    svg_positions: Dict[str, Tuple[float, float]],
    width: int,
    height: int,
    padding: int,
) -> List[Tuple[float, float]]:
    raw_points = [raw_positions[link.node1]]
    raw_points.extend(network.link_vertices.get(link.link_id, []))
    raw_points.append(raw_positions[link.node2])
    transform = make_svg_transform(raw_positions, width, height, padding)
    if network.link_vertices.get(link.link_id):
        return [transform(x, y) for x, y in raw_points]
    return [svg_positions[link.node1], svg_positions[link.node2]]


def write_graph_svg(
    network: EpanetNetwork,
    artifacts: GraphArtifacts,
    sources: Sequence[str],
    outlets: Sequence[str],
    output_path: Path,
    max_highlight_loops: int = 5,
    show_labels: bool = True,
    width: int = 1200,
    height: int = 900,
) -> Path:
    raw_positions = build_visual_positions(network)
    svg_positions = transform_positions(raw_positions, width, height, padding=70)
    reachable = set(artifacts.bfs_order)
    source_set = set(sources)
    outlet_set = set(outlets)
    highlighted_links = {
        link_id
        for loop in artifacts.loops[:max(0, max_highlight_loops)]
        for link_id in loop["links"]
    }

    lines: List[str] = [
        '<?xml version="1.0" encoding="UTF-8"?>',
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{width}" height="{height}" '
        f'viewBox="0 0 {width} {height}" role="img">',
        "<defs>",
        "<style>",
        ".label { font: 10px Arial, sans-serif; fill: #0f172a; }",
        ".small { font: 12px Arial, sans-serif; fill: #334155; }",
        ".title { font: bold 22px Arial, sans-serif; fill: #0f172a; }",
        "</style>",
        "</defs>",
        '<rect x="0" y="0" width="100%" height="100%" fill="#f8fafc"/>',
        '<text x="28" y="36" class="title">Pipe Network Graph Visualization</text>',
        (
            f'<text x="28" y="58" class="small">Nodes: {len(network.nodes)} | '
            f'Active edges: {len(network.active_links())} | '
            f'BFS reachable: {len(reachable)} | DFS loops: {len(artifacts.loops)}</text>'
        ),
    ]

    for link in network.active_links():
        if link.node1 not in svg_positions or link.node2 not in svg_positions:
            continue
        points = link_svg_points(
            network, link, raw_positions, svg_positions, width, height, padding=70
        )
        point_text = " ".join(f"{x:.2f},{y:.2f}" for x, y in points)
        is_highlight = link.link_id in highlighted_links
        stroke = "#f97316" if is_highlight else "#94a3b8"
        width_px = "3.2" if is_highlight else "1.3"
        dash = ' stroke-dasharray="7 4"' if link.kind == "pump" else ""
        opacity = "0.95" if is_highlight else "0.62"
        lines.append(
            f'<polyline points="{point_text}" fill="none" stroke="{stroke}" '
            f'stroke-width="{width_px}" opacity="{opacity}"{dash}/>'
        )

    for node_id in artifacts.node_order:
        if node_id not in svg_positions:
            continue
        node = network.nodes[node_id]
        x, y = svg_positions[node_id]
        is_source = node_id in source_set
        is_outlet = node_id in outlet_set
        is_reachable = node_id in reachable
        radius = 7 if is_source else 5 if is_outlet else 4
        fill = "#22c55e" if is_source else "#facc15" if is_outlet else "#ffffff"
        stroke = "#14532d" if is_source else "#92400e" if is_outlet else "#334155"
        dash = ""
        if not is_reachable and is_source:
            stroke = "#dc2626"
            dash = ' stroke-dasharray="4 3"'
        elif not is_reachable:
            fill = "#e2e8f0"
            stroke = "#dc2626"
            dash = ' stroke-dasharray="4 3"'
        if node.kind == "reservoir":
            lines.append(
                f'<rect x="{x - radius:.2f}" y="{y - radius:.2f}" '
                f'width="{2 * radius:.2f}" height="{2 * radius:.2f}" '
                f'fill="{fill}" stroke="{stroke}" stroke-width="1.6"{dash}/>'
            )
        else:
            lines.append(
                f'<circle cx="{x:.2f}" cy="{y:.2f}" r="{radius}" '
                f'fill="{fill}" stroke="{stroke}" stroke-width="1.6"{dash}/>'
            )
        if show_labels:
            lines.append(
                f'<text x="{x + radius + 2:.2f}" y="{y - radius - 2:.2f}" '
                f'class="label">{escape(node_id)}</text>'
            )

    legend_x = width - 290
    legend_y = 28
    legend = [
        ("#22c55e", "Source: reservoir/tank/input station"),
        ("#facc15", "Outlet: demand node"),
        ("#ffffff", "Normal junction"),
        ("#e2e8f0", "Not reached by BFS"),
        ("#f97316", "DFS loop highlight"),
    ]
    lines.append(
        f'<rect x="{legend_x - 14}" y="{legend_y - 18}" width="270" height="132" '
        'rx="6" fill="#ffffff" stroke="#cbd5e1"/>'
    )
    for idx, (color, text) in enumerate(legend):
        y = legend_y + idx * 24
        lines.append(
            f'<circle cx="{legend_x}" cy="{y}" r="6" fill="{color}" '
            'stroke="#334155" stroke-width="1"/>'
        )
        lines.append(
            f'<text x="{legend_x + 16}" y="{y + 4}" class="small">{escape(text)}</text>'
        )

    lines.append("</svg>")
    output_path.parent.mkdir(parents=True, exist_ok=True)
    output_path.write_text("\n".join(lines), encoding="utf-8")
    return output_path


def write_adjacency_matrix_svg(
    artifacts: GraphArtifacts, output_path: Path, max_size: int = 980
) -> Path:
    n = len(artifacts.node_order)
    cell = max(4.0, min(12.0, max_size / max(1, n)))
    left = 92
    top = 92
    width = int(left + n * cell + 40)
    height = int(top + n * cell + 48)
    stride = max(1, n // 28)

    lines = [
        '<?xml version="1.0" encoding="UTF-8"?>',
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{width}" height="{height}" '
        f'viewBox="0 0 {width} {height}" role="img">',
        "<style>",
        ".label { font: 9px Arial, sans-serif; fill: #0f172a; }",
        ".title { font: bold 20px Arial, sans-serif; fill: #0f172a; }",
        "</style>",
        '<rect x="0" y="0" width="100%" height="100%" fill="#f8fafc"/>',
        '<text x="24" y="34" class="title">Adjacency Matrix Visualization</text>',
        f'<text x="24" y="56" class="label">Matrix size: {n} x {n}</text>',
        f'<rect x="{left}" y="{top}" width="{n * cell:.2f}" height="{n * cell:.2f}" '
        'fill="#ffffff" stroke="#cbd5e1"/>',
    ]

    for i, row in enumerate(artifacts.adjacency_matrix):
        for j, value in enumerate(row):
            if not value:
                continue
            shade = "#0f766e" if value == 1 else "#7c2d12"
            lines.append(
                f'<rect x="{left + j * cell:.2f}" y="{top + i * cell:.2f}" '
                f'width="{cell:.2f}" height="{cell:.2f}" fill="{shade}" opacity="0.9"/>'
            )

    for idx, node_id in enumerate(artifacts.node_order):
        if idx % stride != 0:
            continue
        x = left + idx * cell + cell / 2.0
        y = top + idx * cell + cell / 2.0
        safe_id = escape(node_id)
        lines.append(
            f'<text x="{x:.2f}" y="{top - 8}" class="label" '
            f'transform="rotate(-60 {x:.2f} {top - 8})">{safe_id}</text>'
        )
        lines.append(
            f'<text x="{left - 8}" y="{y + 3:.2f}" class="label" '
            f'text-anchor="end">{safe_id}</text>'
        )

    lines.append("</svg>")
    output_path.parent.mkdir(parents=True, exist_ok=True)
    output_path.write_text("\n".join(lines), encoding="utf-8")
    return output_path


def add_common_arguments(parser: argparse.ArgumentParser) -> None:
    parser.add_argument("inp", type=Path, help="Path to an EPANET .inp file.")
    parser.add_argument(
        "--sources",
        nargs="+",
        help="Fixed-head/input station node IDs. Defaults to reservoirs and tanks.",
    )
    parser.add_argument(
        "--outlets",
        nargs="+",
        help="Outlet node IDs to enforce. Defaults to demand junctions.",
    )
    parser.add_argument(
        "--pattern-step",
        type=int,
        help="Apply EPANET demand pattern multipliers at this zero-based time step.",
    )
    parser.add_argument(
        "--json",
        action="store_true",
        help="Print machine-readable JSON instead of a compact text report.",
    )


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        description="Graph-based inverse pressure solver for EPANET pipe networks."
    )
    subparsers = parser.add_subparsers(dest="command", required=True)

    solve_parser = subparsers.add_parser(
        "solve", help="Solve one steady-state hydraulic snapshot."
    )
    add_common_arguments(solve_parser)

    dsa_parser = subparsers.add_parser(
        "dsa", help="Print graph/DSA structures: adjacency matrix, BFS, DFS, loops."
    )
    add_common_arguments(dsa_parser)

    visualize_parser = subparsers.add_parser(
        "visualize", help="Generate SVG visualizations for the network graph."
    )
    add_common_arguments(visualize_parser)
    visualize_parser.add_argument(
        "--output",
        type=Path,
        default=Path("network_graph.svg"),
        help="Output SVG path for the network graph. Default: network_graph.svg.",
    )
    visualize_parser.add_argument(
        "--matrix-output",
        type=Path,
        default=Path("adjacency_matrix.svg"),
        help="Output SVG path for the adjacency matrix. Default: adjacency_matrix.svg.",
    )
    visualize_parser.add_argument(
        "--highlight-loops",
        type=int,
        default=5,
        help="Number of DFS-detected loops to highlight in orange. Default: 5.",
    )
    visualize_parser.add_argument(
        "--no-labels",
        action="store_true",
        help="Hide node labels in the network SVG.",
    )

    inverse_parser = subparsers.add_parser(
        "inverse", help="Find the minimum source pressure/head needed at input stations."
    )
    add_common_arguments(inverse_parser)
    inverse_parser.add_argument(
        "--min-pressure-psi",
        type=float,
        default=20.0,
        help="Minimum required outlet pressure in psi. Default: 20 psi.",
    )
    inverse_parser.add_argument(
        "--min-source-pressure-psi",
        type=float,
        default=0.0,
        help="Minimum allowed pressure at each input station in psi. Default: 0 psi.",
    )
    inverse_parser.add_argument(
        "--mode",
        choices=["station-pressure", "uplift"],
        default="station-pressure",
        help=(
            "station-pressure minimizes a common pressure head above each source elevation; "
            "uplift minimizes a common additive head applied to the INP source heads."
        ),
    )
    inverse_parser.add_argument(
        "--source-elevation",
        nargs="*",
        default=[],
        metavar="NODE=VALUE",
        help=(
            "Override source elevations in the INP native head units. Useful for reservoirs, "
            "which do not carry an elevation field."
        ),
    )
    inverse_parser.add_argument(
        "--tolerance",
        type=float,
        default=0.01,
        help="Bisection tolerance in INP native head units. Default: 0.01.",
    )
    return parser


def main(argv: Optional[Sequence[str]] = None) -> int:
    parser = build_parser()
    args = parser.parse_args(argv)

    network = parse_inp(args.inp, pattern_step=args.pattern_step)
    sources = args.sources or network.source_ids()
    outlets = args.outlets or default_outlets(network)

    if args.command == "solve":
        source_heads = default_source_heads(network, sources)
        solution = solve_hydraulics(network, source_heads, outlets)
        payload = summarize_solution(network, solution)
        if args.json:
            print(json.dumps(payload, indent=2))
        else:
            print_solve_report(network, source_heads, solution, outlets)
        return 0 if solution.converged else 2

    if args.command == "dsa":
        artifacts = build_graph_artifacts(network, sources)
        payload = summarize_dsa(network, artifacts)
        if args.json:
            print(json.dumps(payload, indent=2))
        else:
            print_dsa_report(network, artifacts, sources)
        return 0

    if args.command == "visualize":
        artifacts = build_graph_artifacts(network, sources)
        graph_path = write_graph_svg(
            network=network,
            artifacts=artifacts,
            sources=sources,
            outlets=outlets,
            output_path=args.output,
            max_highlight_loops=args.highlight_loops,
            show_labels=not args.no_labels,
        )
        matrix_path = write_adjacency_matrix_svg(artifacts, args.matrix_output)
        payload = {
            "network_graph_svg": str(graph_path.resolve()),
            "adjacency_matrix_svg": str(matrix_path.resolve()),
            "nodes": len(network.nodes),
            "active_edges": len(network.active_links()),
            "bfs_reachable": len(artifacts.bfs_order),
            "dfs_loops": len(artifacts.loops),
        }
        if args.json:
            print(json.dumps(payload, indent=2))
        else:
            print_visualization_report(payload)
        return 0

    min_pressure_m = (args.min_pressure_psi / PSI_PER_FT_WATER) * FT_TO_M
    min_source_pressure_m = (args.min_source_pressure_psi / PSI_PER_FT_WATER) * FT_TO_M
    overrides = parse_node_value_pairs(args.source_elevation, network)
    elevations = source_elevations(network, sources, overrides)
    tolerance_m = network.native_head_to_m(args.tolerance)
    result = inverse_pressure_search(
        network=network,
        sources=sources,
        outlets=outlets,
        min_pressure_m=min_pressure_m,
        min_source_pressure_m=min_source_pressure_m,
        mode=args.mode,
        source_elevation_m=elevations,
        tolerance_m=tolerance_m,
    )
    payload = summarize_inverse(network, result)
    if args.json:
        print(json.dumps(payload, indent=2))
    else:
        print_inverse_report(network, result, sources, outlets, args.min_pressure_psi)
    return 0 if result.feasible else 2


def print_solve_report(
    network: EpanetNetwork,
    source_heads: Dict[str, float],
    solution: HydraulicSolution,
    outlets: Sequence[str],
) -> None:
    print("Hydraulic solve")
    print(f"  converged: {solution.converged}")
    print(f"  iterations: {solution.iterations}")
    print(f"  residual norm: {solution.residual_norm:.6g}")
    print(f"  sources: {', '.join(sorted(source_heads))}")
    print(f"  outlets checked: {len(outlets)}")
    if solution.min_pressure_node is not None:
        print(
            "  controlling outlet: "
            f"{solution.min_pressure_node} at "
            f"{network.head_to_native(solution.min_pressure_m):.3f} "
            f"{network.pressure_head_unit_label} "
            f"({network.pressure_head_to_psi(solution.min_pressure_m):.3f} psi)"
        )


def print_inverse_report(
    network: EpanetNetwork,
    result: InverseResult,
    sources: Sequence[str],
    outlets: Sequence[str],
    min_pressure_psi: float,
) -> None:
    print("Inverse pressure search")
    print(f"  feasible: {result.feasible}")
    print(f"  mode: {result.mode}")
    print(f"  sources: {', '.join(sources)}")
    print(f"  outlets checked: {len(outlets)}")
    print(f"  outlet requirement: {min_pressure_psi:.3f} psi")
    if not result.feasible:
        print("  no feasible pressure was bracketed")
        return
    label = "minimum station pressure" if result.mode == "station-pressure" else "minimum uplift"
    print(
        f"  {label}: "
        f"{result.minimum_value_native:.3f} {network.pressure_head_unit_label} "
        f"({result.minimum_value_psi:.3f} psi)"
    )
    print(
        "  controlling outlet: "
        f"{result.controlling_node} at "
        f"{network.head_to_native(result.controlling_pressure_m):.3f} "
        f"{network.pressure_head_unit_label} "
        f"({network.pressure_head_to_psi(result.controlling_pressure_m):.3f} psi)"
    )
    if result.solution is not None:
        print(
            "  hydraulic solve: "
            f"{result.solution.iterations} iterations, residual "
            f"{result.solution.residual_norm:.6g}"
        )
    print("  source heads:")
    for source, head in sorted(result.source_heads_m.items()):
        pressure = head - network.nodes[source].elevation_m
        print(
            f"    {source}: {network.head_to_native(head):.3f} {network.head_unit_label} "
            f"(station pressure {network.head_to_native(pressure):.3f} "
            f"{network.pressure_head_unit_label}, "
            f"{network.pressure_head_to_psi(pressure):.3f} psi)"
        )


def print_dsa_report(
    network: EpanetNetwork, artifacts: GraphArtifacts, sources: Sequence[str]
) -> None:
    edge_count = len(network.active_links())
    loop_rank = edge_count - len(artifacts.node_order) + len(artifacts.dfs_components)
    matrix_preview_size = min(10, len(artifacts.node_order))

    print("DSA graph report")
    print("  graph model: undirected graph")
    print(f"  vertices/nodes: {len(artifacts.node_order)}")
    print(f"  active edges/links: {edge_count}")
    print(f"  sources for BFS: {', '.join(sources)}")
    print(f"  BFS reachable nodes: {len(artifacts.bfs_order)}")
    print(f"  DFS connected components: {len(artifacts.dfs_components)}")
    print(f"  theoretical independent loops: {loop_rank}")
    print(f"  DFS loops listed: {len(artifacts.loops)}")
    print("  algorithms used:")
    print("    adjacency list: graph traversal")
    print("    adjacency matrix: graph representation for DSA submission")
    print("    BFS: reachability from input stations")
    print("    DFS: connected components and loop/cycle detection")
    print("    binary search: minimum feasible source pressure")
    print("    Newton-Raphson iteration: hydraulic balancing")

    print("  adjacency matrix preview:")
    preview_nodes = artifacts.node_order[:matrix_preview_size]
    print("    nodes: " + ", ".join(preview_nodes))
    for row_node, row in zip(preview_nodes, artifacts.adjacency_matrix[:matrix_preview_size]):
        preview = " ".join(str(value) for value in row[:matrix_preview_size])
        print(f"    {row_node}: {preview}")

    print("  BFS order preview:")
    print("    " + ", ".join(artifacts.bfs_order[:20]))

    print("  DFS component sizes:")
    print("    " + ", ".join(str(len(component)) for component in artifacts.dfs_components))

    if artifacts.loops:
        print("  first detected loops:")
        for idx, loop in enumerate(artifacts.loops[:5], start=1):
            print(
                f"    loop {idx}: nodes {' -> '.join(loop['nodes'][:12])}; "
                f"links {', '.join(loop['links'][:12])}"
            )


def print_visualization_report(payload: Dict[str, object]) -> None:
    print("Graph visualizations generated")
    print(f"  network graph SVG: {payload['network_graph_svg']}")
    print(f"  adjacency matrix SVG: {payload['adjacency_matrix_svg']}")
    print(f"  nodes: {payload['nodes']}")
    print(f"  active edges: {payload['active_edges']}")
    print(f"  BFS reachable: {payload['bfs_reachable']}")
    print(f"  DFS loops highlighted/listed: {payload['dfs_loops']}")


if __name__ == "__main__":
    sys.exit(main())
