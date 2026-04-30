# Inverse Pressure Solver for Pipe Networks

This project is a graph-based steady-state hydraulic solver for EPANET `.inp`
networks. It parses nodes, elevations, demands, pipes, reservoirs, tanks, pump
head curves, and link status; solves the nonlinear hydraulic balance; then
searches for the minimum input-station pressure/head needed to keep outlets
above a required pressure.

## What the Solver Does

1. Builds a graph from an EPANET input file.
2. Builds an adjacency list and adjacency matrix for the pipe network.
3. Runs BFS from input stations to find reachable nodes.
4. Runs DFS to find connected components and detect loops/cycles.
5. Solves pipe flows and nodal heads with Newton iterations.
6. Uses Hazen-Williams head loss for pipes:

   `h = 10.67 L |Q|^1.852 / (C^1.852 D^4.871)`

7. Supports minor-loss coefficients and EPANET `HEAD` pump curves.
8. Finds the limiting outlet and the minimum required source condition using
   binary search.

The implementation is a steady-state prototype. It does not simulate tanks over
time, controls over time, water quality, valves, pressure-dependent demand, or
pipe-size cost optimization yet.

## Requirements

Use Python with NumPy installed. In this Codex workspace, the bundled runtime is:

```powershell
& 'C:\Users\nmish\.cache\codex-runtimes\codex-primary-runtime\dependencies\python\python.exe' inverse_pressure_solver.py --help
```

## Basic Usage

Show the DSA structures and algorithms used:

```powershell
& 'C:\Users\nmish\.cache\codex-runtimes\codex-primary-runtime\dependencies\python\python.exe' inverse_pressure_solver.py dsa 'C:\Users\nmish\Downloads\Nishant\Nishant\project_code\data\Net3.inp'
```

Generate SVG graph visualizations:

```powershell
& 'C:\Users\nmish\.cache\codex-runtimes\codex-primary-runtime\dependencies\python\python.exe' inverse_pressure_solver.py visualize 'C:\Users\nmish\Downloads\Nishant\Nishant\project_code\data\Net3.inp' --output visualizations\net3_graph.svg --matrix-output visualizations\net3_adjacency_matrix.svg
```

This creates:

- `visualizations/net3_graph.svg`: physical pipe graph using EPANET
  coordinates, sources, outlets, BFS-unreachable nodes, and highlighted DFS
  loops.
- `visualizations/net3_adjacency_matrix.svg`: adjacency matrix visualization.

Solve the provided Net3 snapshot with the fixed heads already in the `.inp`:

```powershell
& 'C:\Users\nmish\.cache\codex-runtimes\codex-primary-runtime\dependencies\python\python.exe' inverse_pressure_solver.py solve 'C:\Users\nmish\Downloads\Nishant\Nishant\project_code\data\Net3.inp'
```

Find the minimum common station pressure above each selected source elevation:

```powershell
& 'C:\Users\nmish\.cache\codex-runtimes\codex-primary-runtime\dependencies\python\python.exe' inverse_pressure_solver.py inverse 'C:\Users\nmish\Downloads\Nishant\Nishant\project_code\data\Net3.inp' --min-pressure-psi 20
```

Find the minimum common uplift/reduction applied to the source heads already in
the `.inp`:

```powershell
& 'C:\Users\nmish\.cache\codex-runtimes\codex-primary-runtime\dependencies\python\python.exe' inverse_pressure_solver.py inverse 'C:\Users\nmish\Downloads\Nishant\Nishant\project_code\data\Net3.inp' --min-pressure-psi 20 --mode uplift
```

Export machine-readable results:

```powershell
& 'C:\Users\nmish\.cache\codex-runtimes\codex-primary-runtime\dependencies\python\python.exe' inverse_pressure_solver.py inverse 'C:\Users\nmish\Downloads\Nishant\Nishant\project_code\data\Net3.inp' --min-pressure-psi 20 --mode uplift --json
```

## Important Modeling Choices

- Default sources are all reservoirs and tanks. Override this with `--sources`.
- Default outlets are all junctions with positive demand. Override this with
  `--outlets`.
- `station-pressure` mode sets each source head to:

  `source elevation + candidate pressure head`

- `uplift` mode sets each source head to:

  `original INP source head + candidate uplift`

- Source pressure is constrained to be nonnegative by default. Change this with
  `--min-source-pressure-psi`.
- Reservoirs do not have elevations in EPANET. Their source elevation defaults
  to zero unless you provide `--source-elevation River=...`.
- Pump stations in Net3 can add head even when upstream reservoir pressure is
  zero. If the pressure station you care about is downstream of a pump, pass the
  downstream station node in `--sources`.

## Current Verification on Net3

Using the supplied `Net3.inp`, the default steady solve converges in 10 Newton
iterations. The controlling demand outlet is node `153`, with about `103.429 ft`
of pressure head, or `44.839 psi`, under the source heads in the input file.

The DSA report for Net3 shows:

- `97` graph vertices/nodes.
- `117` active graph edges/links.
- BFS reaches `96` nodes from the default sources because the Lake source is
  isolated by a closed pump link in the initial status.
- DFS finds `2` connected components.
- DFS loop detection lists `22` independent loops/cycles.

See [DSA_STEPS.md](DSA_STEPS.md) for the submission-oriented algorithm notes.
