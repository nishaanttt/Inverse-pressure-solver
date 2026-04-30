# Inverse Pressure Solver for Topography-Dependent Pipe Networks

## 1. Title

**Inverse Pressure Solver for Topography-Dependent Pipe Networks using Graph Algorithms and Nonlinear Iteration**

## 2. Problem Statement

The aim of this project is to build a graph-based pipe network solver that finds
the minimum input/source pressure required so that every outlet node satisfies a
given minimum pressure requirement.

The network is topography-dependent, meaning node elevation affects pressure.
Water pressure at a node is not only controlled by source pressure, but also by:

- elevation difference,
- pipe length,
- pipe diameter,
- pipe roughness,
- pipe flow,
- nonlinear head loss,
- pumps and source heads,
- network loops.

The project uses an EPANET input file, `Net3.inp`, as the test dataset.

## 3. Objectives

The main objectives are:

1. Parse an EPANET `.inp` water distribution network file.
2. Represent the pipe network as a graph.
3. Build adjacency list and adjacency matrix representations.
4. Use BFS to find nodes reachable from input stations.
5. Use DFS to find connected components and detect loops.
6. Solve nonlinear hydraulic equations using Newton-Raphson iteration.
7. Use binary search to find the minimum feasible source pressure.
8. Generate graph visualizations and adjacency matrix visualizations.

## 4. Input Dataset

The input file used is:

```text
C:\Users\nmish\Downloads\Nishant\Nishant\project_code\data\Net3.inp
```

Important sections used from the EPANET file:

- `[JUNCTIONS]`: node elevation and demand
- `[RESERVOIRS]`: fixed source heads
- `[TANKS]`: tank elevation and initial level
- `[PIPES]`: pipe endpoints, length, diameter, roughness
- `[PUMPS]`: pump endpoints and pump curve reference
- `[CURVES]`: pump head-flow curves
- `[STATUS]`: open/closed link status
- `[COORDINATES]`: node coordinates for visualization

## 5. Graph Modeling

The water distribution network is modeled as an undirected graph:

```text
G = (V, E)
```

Where:

- `V` is the set of vertices/nodes.
- `E` is the set of edges/links.

In this project:

- A junction, reservoir, or tank is a graph vertex.
- A pipe or pump is a graph edge.

### 5.1 Vertex Data

Each node stores:

```text
node_id
node_type
elevation
demand
source_head
x_coordinate
y_coordinate
```

### 5.2 Edge Data

Each pipe stores:

```text
link_id
start_node
end_node
length
diameter
roughness
minor_loss
status
```

Each pump stores:

```text
link_id
start_node
end_node
pump_curve
status
```

## 6. Data Structures Used

| Data Structure | Purpose |
|---|---|
| Dictionary / Hash Map | Fast lookup of nodes, pipes, pumps, and curves |
| Adjacency List | Efficient BFS, DFS, and loop detection |
| Adjacency Matrix | DSA graph representation and visualization |
| Queue | BFS traversal |
| Recursion / Stack | DFS traversal |
| Matrix / Array | Newton-Raphson linear system |
| List | Store traversal order, components, loops, flows, pressures |

## 7. Adjacency List

An adjacency list stores each node and the nodes directly connected to it.

Example:

```text
101 -> 10, 103, 105
105 -> 101, 107, 263
```

If there are `V` nodes and `E` edges, adjacency list construction takes:

```text
O(V + E)
```

Adjacency list is preferred for this project because pipe networks are sparse.
That means the number of existing edges is much smaller than `V^2`.

Code function:

```text
build_adjacency_list(...)
```

## 8. Adjacency Matrix

An adjacency matrix is a `V x V` matrix.

```text
A[i][j] = 1  if node i is connected to node j
A[i][j] = 0  otherwise
```

For an undirected graph:

```text
A[i][j] = A[j][i]
```

If two nodes have more than one active link between them, the matrix value can
be greater than `1`.

Construction complexity:

```text
O(V^2 + E)
```

Code function:

```text
build_adjacency_matrix(...)
```

## 9. BFS: Breadth-First Search

BFS is used to find all nodes reachable from the input/source stations.

### 9.1 Why BFS is Needed

In a real network, some nodes can be disconnected because a pipe or pump is
closed. A hydraulic solver should only solve the part of the network that is
reachable from sources.

For example, in Net3, the Lake source is isolated initially because one pump
link is closed.

### 9.2 BFS Pseudocode

```text
visited = empty set
queue = all source nodes

while queue is not empty:
    node = queue.pop_front()

    if node is already visited:
        continue

    mark node as visited

    for each neighbor of node:
        if neighbor is not visited:
            store parent of neighbor
            push neighbor into queue
```

### 9.3 BFS Complexity

```text
O(V + E)
```

Code functions:

```text
bfs_spanning_tree(...)
active_nodes_connected_to_sources(...)
initial_guess(...)
```

## 10. DFS: Depth-First Search

DFS explores the graph deeply before backtracking.

DFS is used for two tasks:

1. Connected component detection.
2. Loop/cycle detection.

## 11. Connected Components using DFS

A connected component is a group of nodes where every node can reach every other
node in the same group.

### 11.1 DFS Component Pseudocode

```text
visited = empty set

for each node in graph:
    if node is not visited:
        create new component
        dfs(node)

dfs(node):
    mark node as visited
    add node to current component

    for each neighbor:
        if neighbor is not visited:
            dfs(neighbor)
```

### 11.2 Complexity

```text
O(V + E)
```

Code function:

```text
dfs_connected_components(...)
```

## 12. Loop Detection using DFS

Loops are very important in pipe networks because water can reach the same node
through multiple paths. That means flow distribution is not simple and requires
an iterative solver.

In DFS, a loop is detected when we find an edge that connects the current node
to an already visited ancestor that is not the direct parent edge.

### 12.1 Loop Detection Logic

```text
if neighbor is visited
and neighbor is not parent
and neighbor is an ancestor:
    cycle exists
```

### 12.2 Independent Loop Formula

For an undirected graph:

```text
number of independent loops = E - V + C
```

Where:

- `E` = number of edges
- `V` = number of vertices
- `C` = number of connected components

For Net3:

```text
E = 117
V = 97
C = 2

loops = E - V + C
loops = 117 - 97 + 2
loops = 22
```

So Net3 has:

```text
22 independent loops
```

Code function:

```text
detect_loops_dfs(...)
```

## 13. Hydraulic Theory

The hydraulic part calculates flow and pressure in the network.

### 13.1 Total Head

At a node:

```text
H = z + p/gamma
```

Where:

- `H` = total head
- `z` = elevation head
- `p/gamma` = pressure head

So:

```text
pressure head = H - z
```

This is why elevation matters. A high-elevation node has lower pressure if total
head remains the same.

### 13.2 Pressure Conversion

For US customary units:

```text
1 ft of water head = 0.4335 psi
```

So:

```text
pressure_psi = pressure_head_ft * 0.4335
```

## 14. Pipe Head Loss Derivation

This project uses the Hazen-Williams equation.

The head loss in a pipe is:

```text
h_f = 10.67 * L * |Q|^1.852 / (C^1.852 * D^4.871)
```

Where:

- `h_f` = pipe head loss
- `L` = pipe length
- `Q` = flow rate
- `C` = Hazen-Williams roughness coefficient
- `D` = pipe diameter

Because flow has direction, the implementation uses:

```text
h_f = R * Q * |Q|^(n - 1)
```

Where:

```text
R = 10.67 * L / (C^1.852 * D^4.871)
n = 1.852
```

Therefore:

```text
h_f = R * Q * |Q|^0.852
```

This keeps the sign of flow:

- positive `Q` means flow from node1 to node2,
- negative `Q` means flow from node2 to node1.

## 15. Minor Loss

Minor losses are added using:

```text
h_m = K * V^2 / (2g)
```

Flow velocity is:

```text
V = Q / A
```

Area is:

```text
A = pi * D^2 / 4
```

Substituting:

```text
h_m = K * (Q/A)^2 / (2g)
```

For signed flow:

```text
h_m = K * Q * |Q| / (2gA^2)
```

Total pipe loss:

```text
h_pipe = h_f + h_m
```

## 16. Pump Head

Pump head is taken from a pump curve.

Example:

```text
flow Q -> pump head H_p(Q)
```

A pump adds head, so in the edge equation it is treated as negative head loss:

```text
h_pump_edge = -H_p(Q)
```

This means the downstream node gets extra head from the pump.

## 17. Hydraulic Equations

For every link between node `i` and node `j`:

```text
H_i - H_j - h_link(Q) = 0
```

This is the energy equation.

For every demand node:

```text
flow entering node - flow leaving node = demand
```

In the code, using the chosen sign convention:

```text
demand + outgoing_flow - incoming_flow = 0
```

Together, these equations form a nonlinear system.

## 18. Why Iteration is Required

The equation is nonlinear because pipe head loss depends on:

```text
|Q|^1.852
```

So we cannot solve it with a simple linear equation once. We need an iterative
method.

This project uses:

```text
Newton-Raphson iteration
```

## 19. Newton-Raphson Derivation

Let all unknown flows and heads be stored in vector:

```text
x = [Q1, Q2, Q3, ..., H1, H2, H3, ...]
```

Let the system residual be:

```text
F(x) = 0
```

Newton-Raphson linearizes the nonlinear system around the current guess:

```text
F(x + delta) approximately equals F(x) + J(x) * delta
```

We want:

```text
F(x + delta) = 0
```

So:

```text
F(x) + J(x) * delta = 0
```

Therefore:

```text
J(x) * delta = -F(x)
```

Then update:

```text
x_new = x_old + delta
```

This repeats until the residual error is very small.

Code functions:

```text
solve_hydraulics(...)
residual_and_jacobian(...)
pipe_delta_and_derivative(...)
```

## 20. Derivative of Pipe Head Loss

Pipe head loss:

```text
h_f = R * Q * |Q|^(n - 1)
```

Derivative:

```text
dh_f/dQ = R * n * |Q|^(n - 1)
```

Where:

```text
n = 1.852
```

This derivative is used in the Jacobian matrix for Newton-Raphson.

## 21. Binary Search for Minimum Pressure

The inverse pressure problem is solved using binary search.

### 21.1 Why Binary Search Works

Pressure feasibility is monotonic:

```text
if source pressure P works,
then any pressure greater than P also works
```

And:

```text
if source pressure P fails,
then any pressure less than P also fails
```

Therefore, binary search can be used to find the minimum feasible pressure.

### 21.2 Binary Search Pseudocode

```text
low = minimum possible pressure
high = pressure known to be feasible

while high - low > tolerance:
    mid = (low + high) / 2

    run hydraulic solver at pressure mid

    if all outlets satisfy minimum pressure:
        high = mid
    else:
        low = mid

answer = high
```

Code functions:

```text
binary_search_minimum_feasible(...)
inverse_pressure_search(...)
```

### 21.3 Complexity

```text
O(log((high - low) / tolerance) * hydraulic_solver_cost)
```

## 22. Hardy Cross Note

Hardy Cross is another iterative method for looped pipe networks. It balances
flow corrections loop by loop.

This project does not use Hardy Cross in the code. It uses Newton-Raphson
instead, because Newton-Raphson solves all loops and node equations together.

Hardy Cross correction has the form:

```text
Delta Q = - sum(h) / sum(n * r * |Q|^(n - 1))
```

Where:

- `h` = head loss in each loop pipe
- `r` = resistance coefficient
- `n` = flow exponent

Newton-Raphson is more general for this implementation because it can include:

- multiple sources,
- pump curves,
- many loops,
- nodal continuity equations,
- nonlinear pipe losses.

## 23. Program Flow

The full program flow is:

```text
Start
  |
  v
Read EPANET INP file
  |
  v
Create nodes and links
  |
  v
Build adjacency list and adjacency matrix
  |
  v
Run BFS from sources
  |
  v
Run DFS for components and loops
  |
  v
Run Newton-Raphson hydraulic solver
  |
  v
Find minimum outlet pressure
  |
  v
Run binary search for minimum source pressure
  |
  v
Generate graph visualizations
  |
  v
End
```

## 24. Commands to Run the Project

First open PowerShell and go to the project folder:

```powershell
cd "C:\Users\nmish\OneDrive\Documents\New project"
```

### 24.1 DSA Report

```powershell
& 'C:\Users\nmish\.cache\codex-runtimes\codex-primary-runtime\dependencies\python\python.exe' inverse_pressure_solver.py dsa 'C:\Users\nmish\Downloads\Nishant\Nishant\project_code\data\Net3.inp'
```

### 24.2 Hydraulic Pressure Solve

```powershell
& 'C:\Users\nmish\.cache\codex-runtimes\codex-primary-runtime\dependencies\python\python.exe' inverse_pressure_solver.py solve 'C:\Users\nmish\Downloads\Nishant\Nishant\project_code\data\Net3.inp'
```

### 24.3 Minimum Pressure Search

```powershell
& 'C:\Users\nmish\.cache\codex-runtimes\codex-primary-runtime\dependencies\python\python.exe' inverse_pressure_solver.py inverse 'C:\Users\nmish\Downloads\Nishant\Nishant\project_code\data\Net3.inp' --min-pressure-psi 20 --mode uplift
```

### 24.4 Visualization

```powershell
& 'C:\Users\nmish\.cache\codex-runtimes\codex-primary-runtime\dependencies\python\python.exe' inverse_pressure_solver.py visualize 'C:\Users\nmish\Downloads\Nishant\Nishant\project_code\data\Net3.inp' --output visualizations\net3_graph.svg --matrix-output visualizations\net3_adjacency_matrix.svg
```

## 25. Results for Net3

### 25.1 DSA Results

```text
vertices/nodes: 97
active edges/links: 117
BFS reachable nodes: 96
DFS connected components: 2
theoretical independent loops: 22
DFS loops listed: 22
```

### 25.2 Hydraulic Solve Results

```text
converged: True
iterations: 10
residual norm: 8.65257e-10
sources: 1, 2, 3, Lake, River
outlets checked: 59
controlling outlet: 153
minimum outlet pressure: 103.429 ft
minimum outlet pressure: 44.839 psi
```

### 25.3 Inverse Pressure Search Results

For minimum outlet pressure requirement:

```text
20 psi
```

The result is:

```text
feasible: True
minimum uplift: -13.100 ft
minimum uplift: -5.679 psi
controlling outlet: 153
```

The negative uplift means the original source heads in the Net3 file are already
more than enough for a 20 psi minimum outlet requirement. The solver can reduce
source head until it reaches the lower source-pressure constraint.

## 26. Visualization Results

The project generates two SVG files:

```text
visualizations/net3_graph.svg
visualizations/net3_adjacency_matrix.svg
```

### 26.1 Network Graph Visualization

File:

```text
visualizations/net3_graph.svg
```

Meaning of colors:

- Green nodes: sources/input stations
- Yellow nodes: outlet/demand nodes
- Red dashed nodes: not reached by BFS
- Orange edges: DFS loop highlights
- Grey edges: active pipes/pumps

### 26.2 Adjacency Matrix Visualization

File:

```text
visualizations/net3_adjacency_matrix.svg
```

Meaning:

- A filled cell means two nodes are connected.
- Empty cell means no direct connection.
- The matrix is symmetric because the graph is treated as undirected.

## 27. Complexity Analysis

| Step | Algorithm | Time Complexity |
|---|---|---|
| Parse file | Line-by-line parsing | `O(N)` |
| Build adjacency list | Graph construction | `O(V + E)` |
| Build adjacency matrix | Matrix construction | `O(V^2 + E)` |
| BFS | Queue traversal | `O(V + E)` |
| DFS components | Recursive DFS | `O(V + E)` |
| DFS loop detection | DFS with ancestor check | `O(V + E)` |
| Binary search | Search over pressure range | `O(log R)` |
| Newton-Raphson | Matrix solve per iteration | approximately `O(k * n^3)` |

Where:

- `N` = number of lines in input file
- `V` = number of graph nodes
- `E` = number of graph edges
- `R` = pressure search range divided by tolerance
- `k` = Newton-Raphson iterations
- `n` = number of hydraulic unknowns

## 28. Important Code Files

| File | Purpose |
|---|---|
| `inverse_pressure_solver.py` | Main parser, DSA algorithms, hydraulic solver, binary search, visualization |
| `DSA_STEPS.md` | DSA-focused explanation |
| `README.md` | How to run the project |
| `visualizations/net3_graph.svg` | Network graph output |
| `visualizations/net3_adjacency_matrix.svg` | Adjacency matrix output |

## 29. Limitations

This is a steady-state solver. It currently does not simulate:

- tank levels changing over time,
- time-based pump controls,
- valves,
- water quality,
- pressure-dependent demand,
- pipe-size cost optimization.

These can be added as future work.

## 30. Future Scope

Possible improvements:

1. Add Dijkstra's algorithm for shortest path from source to outlet.
2. Add Prim's or Kruskal's algorithm for minimum spanning tree comparison.
3. Add pressure heatmap visualization.
4. Export node pressure and pipe flow results to CSV.
5. Add a menu-based interface for easier demonstration.
6. Add pipe-size optimization for cost reduction.
7. Add Hardy Cross loop-by-loop solver as an alternative method.

## 31. Conclusion

This project combines Data Structures and Algorithms with hydraulic network
analysis. The pipe network is represented as a graph using adjacency lists and
an adjacency matrix. BFS is used to determine reachable nodes from input
stations. DFS is used to detect connected components and loops. The hydraulic
system is solved using Newton-Raphson iteration because pipe head loss is
nonlinear. Finally, binary search is used to find the minimum feasible source
pressure that satisfies all outlet pressure requirements.

For the Net3 dataset, the graph contains `97` nodes and `117` active edges. BFS
finds `96` reachable nodes, DFS finds `2` connected components, and the network
has `22` independent loops. The hydraulic solver converges in `10` iterations,
and the controlling outlet is node `153`.

