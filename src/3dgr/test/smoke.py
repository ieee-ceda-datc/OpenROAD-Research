"""Route two layer stacks and check AP coverage, direction and local nets."""

from pathlib import Path
import subprocess
import sys
import tempfile


def write_problem(path, vertical_first, mode):
    nx, ny = 12, 15
    # local_ap models the M1/M2 same-GCell case that formerly failed to
    # materialize a routing edge. The other APs need not share that cell.
    nets = {
        "signal": [[(0, 2, 4)], [(0, 7, 5)]],
        "local_ap": [[(0, 11, 8)], [(1, 11, 8), (0, 11, 8), (0, 10, 8)]],
        "fixed_hbt": [[(0, 3, 5)], [(9, 6, 7)]],
        "same_cell": [[(3, 1, 1), (3, 1, 2)], [(9, 1, 2)]],
        "fanout": [[(0, 4, 5)], [(7, 1, 3)], [(8, 2, 4)]],
    }
    if mode == "local":
        nets = {name: nets[name] for name in ("local_ap", "same_cell")}
    elif mode == "empty":
        nets = {}
    directions = [(layer + vertical_first) % 2 for layer in range(10)]
    with path.open("w") as f:
        print("PIN3D_F3DGR_V1", 2000, nx, ny, 10, len(nets), file=f)
        print(*([5700] * (nx - 1)), file=f)
        print(*([5700] * (ny - 1)), file=f)
        for layer, direction in enumerate(directions):
            print(f"M{layer+1}", direction, 140, 140, 0.1, 0.1, 0.2, file=f)
            caps = []
            for x in range(nx):
                for y in range(ny):
                    has_edge = y + 1 < ny if direction else x + 1 < nx
                    caps.append(max(10 - layer, 2) if layer and has_edge else 0)
            print(*caps, file=f)
        for name, pins in nets.items():
            print(name, len(pins), file=f)
            for points in pins:
                print(len(points), *(v for p in points for v in p), file=f)
    return nets, directions


def verify(path, nets, directions):
    lines = iter(path.read_text().splitlines())
    if next(lines) != f"PIN3D_ROUTES_V1 {len(nets)}":
        raise ValueError("Missing subnet records")
    for name, pins in nets.items():
        actual, nseg = next(lines).split()
        if actual != name:
            raise ValueError(f"Wrong net {actual} for {name}")
        common_cells = set.intersection(*[{p[1:] for p in pin} for pin in pins])
        if common_cells:
            if nseg != "0":
                raise ValueError(f"Expected a local stack on {name}")
            continue
        edges = {}
        for _ in range(int(nseg)):
            coords = list(map(int, next(lines).split()))
            a, b = tuple(coords[:3]), tuple(coords[3:])
            axes = [i for i in range(3) if a[i] != b[i]]
            if len(axes) != 1:
                raise ValueError(f"Invalid edge {a}, {b}")
            axis = axes[0]
            if axis != 0 and (a[0] == 0 or directions[a[0]] != axis - 1):
                raise ValueError(f"Wrong metal direction {a}, {b}")
            start, end = sorted((a, b))
            for step in range(start[axis], end[axis]):
                u = start[:axis] + (step,) + start[axis + 1:]
                v = start[:axis] + (step + 1,) + start[axis + 1:]
                edges.setdefault(u, set()).add(v)
                edges.setdefault(v, set()).add(u)
        if not edges:
            raise ValueError(f"Missing nonlocal route for {name}")
        todo = [next(iter(edges))]
        seen = set()
        while todo:
            node = todo.pop()
            if node not in seen:
                seen.add(node)
                todo.extend(edges[node])
        if any(seen.isdisjoint(pin) for pin in pins) or set(edges) - seen:
            raise ValueError(f"Disconnected route for {name}")
    if next(lines, None) is not None:
        raise ValueError("Unexpected trailing lines")


if __name__ == "__main__":
    binary, lut = sys.argv[1:]
    with tempfile.TemporaryDirectory() as tmp:
        source, target = Path(tmp) / "input.txt", Path(tmp) / "routes.txt"
        for vertical, mode in [(0, "all"), (1, "all"), (1, "local"), (0, "empty")]:
            expected, directions = write_problem(source, vertical, mode)
            subprocess.run([binary, source, target, lut, "2"], check=True, cwd=tmp)
            verify(target, expected, directions)
