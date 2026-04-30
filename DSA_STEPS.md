# DSA Steps Used in the Pipe Network Project

This version is written for a Data Structures and Algorithms course. The
hydraulic problem is still solved, but the main project structure is presented
as graph algorithms plus search/iteration.

## 1. Graph Representation

Each water network is converted into an undirected graph.

- Vertex: junction, reservoir, or tank.
- Edge: pipe or pump.
- Vertex data: elevation, demand, source head.
- Edge data: length, diameter, roughness, status, pump curve.

Code location:

- `build_adjacency_list(...)`
- `build_adjacency_matrix(...)`
- `build_graph_artifacts(...)`

Data structures used:

- Dictionary/hash map for node lookup: `Dict[str, Node]`
- Dictionary/hash map for edge lookup: `Dict[str, Pipe]`, `Dict[str, Pump]`
- Adjacency list: `Dict[str, List[GraphEdge]]`
- Adjacency matrix: `List[List[int]]`

Time complexity:

- Build adjacency list: `O(V + E)`
- Build adjacency matrix: `O(V^2 + E)`

## 2. Adjacency List

The adjacency list stores only actual pipe/pump connections, so it is efficient
for sparse networks like Net3.

Example:

```text
101 -> 10, 103, 105
105 -> 101, 107, 263
```

Used for:

- BFS traversal
- DFS traversal
- Loop detection
- Initial hydraulic flow guess

## 3. Adjacency Matrix

The adjacency matrix is built for DSA demonstration and reporting.

If `matrix[i][j] = 1`, then node `i` is directly connected to node `j`.
If there are parallel active links, the value can be greater than `1`.

Command:

```powershell
& 'C:\Users\nmish\.cache\codex-runtimes\codex-primary-runtime\dependencies\python\python.exe' inverse_pressure_solver.py dsa 'C:\Users\nmish\Downloads\Nishant\Nishant\project_code\data\Net3.inp'
```

The matrix can also be exported as an SVG visualization:

```powershell
& 'C:\Users\nmish\.cache\codex-runtimes\codex-primary-runtime\dependencies\python\python.exe' inverse_pressure_solver.py visualize 'C:\Users\nmish\Downloads\Nishant\Nishant\project_code\data\Net3.inp' --matrix-output visualizations\net3_adjacency_matrix.svg
```

## 4. BFS: Reachability from Input Stations

BFS starts from the selected source nodes and visits the network level by level.

Purpose in this project:

- Find which nodes are reachable from input stations.
- Remove disconnected/isolated components from the hydraulic solve.
- Build a spanning tree used for initial flow estimates.

Code location:

- `bfs_spanning_tree(...)`
- `active_nodes_connected_to_sources(...)`
- `initial_guess(...)`

Pseudocode:

```text
queue = all source nodes
while queue is not empty:
    node = queue.pop_front()
    mark node visited
    for each neighbor of node:
        if neighbor is unvisited:
            store parent
            queue.push_back(neighbor)
```

Time complexity: `O(V + E)`

## 5. DFS: Connected Components

DFS recursively explores as deep as possible before backtracking.

Purpose in this project:

- Count connected components.
- Detect isolated sources or disconnected areas.

Code location:

- `dfs_connected_components(...)`

Time complexity: `O(V + E)`

## 6. DFS Loop/Cycle Detection

Loops are important in pipe networks because flow can circulate around multiple
paths. DFS detects a loop when it finds an already visited ancestor that is not
the direct parent edge.

Purpose in this project:

- Identify network loops/cycles for DSA reporting.
- Show why an iterative hydraulic solver is needed in looped networks.

Code location:

- `detect_loops_dfs(...)`

Formula also used:

```text
independent loops = E - V + C
```

Where:

- `E` = number of active edges
- `V` = number of vertices
- `C` = number of connected components

For Net3:

```text
E = 117
V = 97
C = 2
loops = 117 - 97 + 2 = 22
```

## 7. Binary Search for Minimum Pressure

The inverse pressure problem is monotonic:

- If a pressure works, any higher pressure should also work.
- If a pressure fails, any lower pressure will also fail.

That makes binary search suitable.

Code location:

- `binary_search_minimum_feasible(...)`
- `inverse_pressure_search(...)`

Pseudocode:

```text
low = minimum allowed source pressure
high = pressure known to satisfy all outlets
while high - low > tolerance:
    mid = (low + high) / 2
    if hydraulic_solver(mid) satisfies every outlet:
        high = mid
    else:
        low = mid
answer = high
```

Time complexity:

```text
O(log((high - low) / tolerance) * hydraulic_solve_cost)
```

## 8. Iterative Hydraulic Solver

This implementation uses Newton-Raphson iteration, not Hardy Cross.

Reason:

- Hardy Cross balances one loop at a time.
- Newton-Raphson solves all node continuity equations and link head-loss
  equations together.
- It still demonstrates iteration, convergence, residual error, and nonlinear
  equation solving.

Code location:

- `solve_hydraulics(...)`
- `residual_and_jacobian(...)`
- `pipe_delta_and_derivative(...)`

Iteration logic:

```text
guess flows and heads
repeat:
    compute residual errors
    build Jacobian matrix
    solve linear correction system
    update flows and heads
until residual < tolerance
```

## 9. DSA Output for Net3

Run:

```powershell
& 'C:\Users\nmish\.cache\codex-runtimes\codex-primary-runtime\dependencies\python\python.exe' inverse_pressure_solver.py dsa 'C:\Users\nmish\Downloads\Nishant\Nishant\project_code\data\Net3.inp'
```

Observed output:

```text
vertices/nodes: 97
active edges/links: 117
BFS reachable nodes: 96
DFS connected components: 2
theoretical independent loops: 22
DFS loops listed: 22
```

## 10. Graph Visualization

The project now exports two SVG files:

- Network graph visualization
- Adjacency matrix visualization

Run:

```powershell
& 'C:\Users\nmish\.cache\codex-runtimes\codex-primary-runtime\dependencies\python\python.exe' inverse_pressure_solver.py visualize 'C:\Users\nmish\Downloads\Nishant\Nishant\project_code\data\Net3.inp' --output visualizations\net3_graph.svg --matrix-output visualizations\net3_adjacency_matrix.svg
```

The network graph SVG shows:

- Green nodes: sources/input stations.
- Yellow nodes: outlet/demand nodes.
- Red dashed nodes: nodes not reached by BFS.
- Orange edges: DFS-detected loop highlights.
- Grey edges: active pipes/pumps.

The adjacency matrix SVG shows graph connectivity. A filled cell means the row
node is directly connected to the column node.

## 11. Suggested Viva/Presentation Explanation

The water distribution system is modeled as a graph. I first parse the EPANET
file and store the network using hash maps. Then I build an adjacency list for
efficient graph traversal and an adjacency matrix for DSA representation. BFS is
used to find all nodes reachable from the input stations. DFS is used to find
connected components and detect loops in the network. I also export SVG
visualizations of the physical graph and adjacency matrix. Since looped pipe
networks have nonlinear head-loss equations, I use Newton-Raphson iteration to
balance flows and pressures. Finally, I use binary search to find the minimum
source pressure that satisfies the required outlet pressure.
