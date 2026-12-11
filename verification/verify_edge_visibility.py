"""用两端的视线和每个孔的一个内点，检查一个机位能否看全一条原边。

边界是互不接触的简单多边形，即每圈都没有自交。第一圈是外框，其余是孔。
坐标用整数或分数，视线允许沿边。只有完整看见一条原边才算覆盖。
直接运行本文件，会在二十三边实例上验证四个机位的分工，并检查即使机位可以
任意摆放，仍有四条边必须由四台不同的相机负责。
"""

from fractions import Fraction
from itertools import combinations, pairwise

from verify_strip_obstruction import five_camera_cover, geometry, inward_sides, side, sides, verify_geometry


def location(p, loop):
    """返回点相对一圈边界的位置。外部、边界和内部依次记为 -1、0、1。"""
    inside = False
    for a, b in sides(loop):
        turn = side(a, b, p)
        if turn == 0 and all(min(x, y) <= v <= max(x, y) for x, y, v in zip(a, b, p)):
            return 0
        if (a[1] > p[1]) != (b[1] > p[1]) and (turn > 0) == (b[1] > a[1]):
            inside = not inside
    return 1 if inside else -1


def interior_point(loop):
    """在不经过顶点的水平线上，取最左一段孔内区间的中点。"""
    y0, y1 = sorted({p[1] for p in loop})[:2]
    y = Fraction(y0 + y1, 2)
    xs = sorted(
        x0 + (y - a) * (x1 - x0) / (b - a)
        for (x0, a), (x1, b) in sides(loop) if min(a, b) < y < max(a, b)
    )
    return (xs[0] + xs[1]) / 2, y


def segment_visible(p, q, loops):
    """沿候选视线标出它与各圈边界的交点，逐段检查视线是否进入了禁区。"""
    def free(x):
        return location(x, loops[0]) >= 0 and all(location(x, h) <= 0 for h in loops[1:])

    if p == q:
        return free(p)
    dx, dy = q[0] - p[0], q[1] - p[1]
    axis = 0 if dx else 1
    cuts = {Fraction(0), Fraction(1)}
    for loop in loops:
        for a, b in sides(loop):
            at_p, at_q = side(a, b, p), side(a, b, q)
            if at_p == at_q:
                if at_p == 0:
                    for r in (a, b):
                        t = Fraction(r[axis] - p[axis], q[axis] - p[axis])
                        if 0 < t < 1:
                            cuts.add(t)
                continue
            t = Fraction(at_p, at_p - at_q)
            if 0 < t < 1 and side(p, q, a) * side(p, q, b) <= 0:
                cuts.add(t)
    for lo, hi in pairwise(sorted(cuts)):
        t = (lo + hi) / 2
        if not free((p[0] + t * dx, p[1] + t * dy)):
            return False
    # 可通视区域包括边界，并且是闭的。各小段内部可见，就包括它们的端点。
    return True


def surrounds(p, a, b, w):
    """检查孔内点 w 是否严格落在由机位和原边两端围成的三角形中。"""
    turns = side(p, a, w), side(a, b, w), side(b, p, w)
    return min(turns) > 0 or max(turns) < 0


def visible_edges(camera, loops, witnesses):
    """返回能从机位完整看见的原边。每个孔的代表点必须严格在孔内。"""
    if len(witnesses) != len(loops) - 1 or any(
        location(w, h) != 1 for h, w in zip(loops[1:], witnesses)
    ):
        raise ValueError("每个孔都需要一个严格在孔内的点。")
    visible = {v for loop in loops for v in loop if segment_visible(camera, v, loops)}
    return {(a, b) for loop in loops for a, b in sides(loop)
            if a in visible and b in visible
            and not any(surrounds(camera, a, b, w) for w in witnesses)}


def left_part(polygon, a, b):
    """保留直线左侧及线上的部分。交集只有单点或线段时也会保留。"""
    clipped = []
    for p, q in sides(polygon) if polygon else ():
        s, t = side(a, b, p), side(a, b, q)
        if s >= 0:
            clipped.append(p)
        if s * t < 0:
            k = Fraction(s, s - t)
            clipped.append(tuple(u + k * (v - u) for u, v in zip(p, q)))
    return clipped


def four_distinct_views_required(points, boundaries, faces):
    """四条指定孔边各需要不同的机位。检查每两条的可站位置都不相交。"""
    outer_lines = []
    for hole in boundaries[1:]:
        # 两个孔都是凸五边形。面向孔边的机位必须在该边外侧或边线上。
        inward = inward_sides([points[v] for v in hole])
        for i in (1, 3):
            u, v = inward[i]
            outer_lines.append((v, u))
    for first, second in combinations(outer_lines, 2):
        for face in faces:
            possible = left_part([points[v] for v in face], *first)
            if left_part(possible, *second):
                raise RuntimeError("有一个自由区域的点同时满足两条边各自的朝向要求。")


def main():
    points, boundaries, faces, target_faces = geometry()
    verify_geometry(points, boundaries, faces, target_faces)
    four_distinct_views_required(points, boundaries, faces)
    loops = [[points[v] for v in loop] for loop in boundaries]
    witnesses = [interior_point(hole) for hole in loops[1:]]
    views = {v: visible_edges(p, loops, witnesses) for v, p in points.items()}
    for v, a, b in five_camera_cover(points, boundaries):
        if (points[a], points[b]) not in views[v] and (points[b], points[a]) not in views[v]:
            raise RuntimeError(f"原五机位证书的这一条边未通过复核：{v}, {a}, {b}")
    all_edges = {e for loop in loops for e in sides(loop)}
    for count in range(1, 6):
        for group in combinations(points, count):
            if set().union(*(views[v] for v in group)) == all_edges:
                if count != 4:
                    raise RuntimeError("四台的可行方案与四条边所需的机位数未能吻合。")
                print("二十三边实例的原五机位方案逐边通过。四个机位 "
                      + "、".join(group) + " 也覆盖了全部二十三条边。")
                print("四条指定孔边中任意两条的可站区域都没有交点。"
                      "机位可以任意摆放时，本实例最少需要四台。")
                return
    raise RuntimeError("已知五机位方案应当能覆盖全部原边。")


if __name__ == "__main__":
    main()
