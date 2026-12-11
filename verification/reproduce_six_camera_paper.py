"""Reproduce the finite certificate in the paper using only the Python standard library.

Run from any directory with Python 3.10 or later. The companion modules must
be in the same directory as this file.
"""

from rigid_fifteen_example import geometry, verify
from verify_six_endpoint_intervals import verify_bound
from verify_six_lower_bound import possible_views, verify_groups
from verify_strip_obstruction import sides


def main():
    points, rings, triangles = geometry("six")
    double_area, _ = verify("six")
    edges = [e for ring in rings for e in sides(ring)]
    vertex_views = [
        frozenset(i for i, (a, b) in enumerate(edges)
                  if any({v, a, b} <= set(t) for t in triangles))
        for v in range(len(points))
    ]
    guards = (0, 2, 5, 6, 8, 11)
    if set().union(*(vertex_views[v] for v in guards)) != set(range(15)):
        raise ValueError("The proposed six guards miss a boundary edge.")

    lines, candidates, maximal = possible_views(points, rings)
    verify_groups(maximal)
    interval_points, interval_views, interval_maximal = verify_bound()
    if maximal != set(vertex_views) or maximal != set(map(frozenset, interval_maximal)):
        raise ValueError("The two enumerations and the vertex witnesses disagree.")
    if (double_area, lines, candidates, interval_points, interval_views) != (316512, 103, 1667, 1667, 44):
        raise ValueError("An intermediate count differs from the reported certificate.")

    print(f"Double area of the domain: {double_area}")
    print(f"Distinct vertex-pair lines: {lines}. Arrangement vertices in the domain: {candidates}.")
    print(f"Endpoint-interval check: {interval_views} views, with the same maximal triples.")
    print("Vertex witnesses (Table 1):")
    for v, group in enumerate(vertex_views):
        print(f"  {v:2d}: {tuple(sorted(group))}")
    print("Triple weights: 2 or 5. All edges together: 11.")
    print("Five disjoint triples would have weight 10 + 3k, excluding five guards.")
    print(f"Six-guard cover: {guards}. Verified minimum: 6.")


if __name__ == "__main__":
    main()
