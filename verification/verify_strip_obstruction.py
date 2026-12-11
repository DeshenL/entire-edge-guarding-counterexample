"""核验一张固定的二十三边、双孔图中，至少要选九个顶点才能碰到全部贴边三角形。

“碰到”指所选点是该三角形的三个顶点之一。一个机位也可能越过三角形
之间的分界线看全别处的原边，因此这个数字只适用于这里给定的选点方法。
本图另有五个实际机位足以看全二十三条边。运行本文件可复核划分、
上述选点数以及五个机位所负责的每条原边。所有几何运算均为整数。
"""

from collections import Counter
from itertools import combinations, pairwise
from math import comb

from verify_nine_edges import edge


def geometry():
    """返回点名到坐标的表、三圈边界、全部三角形、含原边的三角形。"""
    hole = [(-2, 5), (-5, 1), (-9, 3), (-9, 7), (-5, 9)]
    rim = [(0, 0), (-5, -2), (-10, 0), (-12, 5), (-10, 10), (-5, 12), (0, 10)]
    left = [f"A{i}" for i in range(5)]
    outer_left = [f"b{i}" for i in range(7)]
    right = [f"R{i}" for i in range(5)]
    outer_right = ["b0", *(f"r{i}" for i in range(1, 7))]
    mirror_names = dict(zip(left + outer_left, right + outer_right))
    points = dict(zip(left + outer_left, hole + rim))
    points.update({mirror_names[name]: (y - x, y) for name, (x, y) in points.items()})

    outer = outer_left + outer_right[:0:-1]
    left_faces = []
    for i in range(5):
        following = left[(i + 1) % 5]
        left_faces.append((left[i], outer_left[i], outer_left[i + 1]))
        left_faces.append((left[i], outer_left[i + 1], following))
    left_faces.append(("A0", "b5", "b6"))
    right_faces = [tuple(mirror_names[name] for name in f) for f in left_faces]
    bridge = ("b0", "b6", "r6")
    target_faces = left_faces + right_faces + [bridge]
    centers = [("A0", "b0", "b6"), ("R0", "b0", "r6")]
    return points, (outer, left, right), target_faces + centers, target_faces


def sides(polygon):
    return pairwise([*polygon, polygon[0]])


def twice_area(points, polygon):
    return abs(sum(points[a][0] * points[b][1] - points[b][0] * points[a][1]
                   for a, b in sides(polygon)))


def interiors_are_disjoint(first, second):
    """对于两个有面积的凸多边形，沿各边垂线比较投影，检查内部是否互不相交。"""
    for u, v in (*sides(first), *sides(second)):
        normal = (u[1] - v[1], v[0] - u[0])
        a = [normal[0] * x + normal[1] * y for x, y in first]
        b = [normal[0] * x + normal[1] * y for x, y in second]
        if max(a) <= min(b) or max(b) <= min(a):
            return True
    return False


def verify_geometry(points, boundaries, faces, target_faces):
    if len(set(points.values())) != 23 or len(faces) != 25:
        raise ValueError("坐标或三角形数目不符。")
    raw_edges = {edge(a, b) for loop in boundaries for a, b in sides(loop)}
    incidence = Counter(edge(u, v) for face in faces for u, v in sides(face))
    if any(incidence[e] != 1 for e in raw_edges) or any(
        count != 2 for e, count in incidence.items() if e not in raw_edges
    ):
        raise ValueError("外框、孔或内部连线的邻接关系不符。")
    targets = [f for f in faces if any(edge(u, v) in raw_edges for u, v in sides(f))]
    if targets != target_faces or len(targets) != 23:
        raise ValueError("贴边三角形与标记不符。")
    areas = [twice_area(points, f) for f in faces]
    outer, left, right = boundaries
    expected_area = twice_area(points, outer) - twice_area(points, left) - twice_area(points, right)
    if min(areas) <= 0 or sum(areas) != expected_area:
        raise ValueError("三角形退化或总面积不符。")
    triangles = [[points[v] for v in f] for f in faces]
    if any(not interiors_are_disjoint(a, b) for a, b in combinations(triangles, 2)):
        raise ValueError("有两个三角形的内部相交。")
    return expected_area


def first_cover(points, target_faces, count):
    """列举给定数目的全部顶点组合，返回第一组能碰到每个贴边面的顶点。"""
    incident = {
        v: sum(1 << i for i, triangle in enumerate(target_faces) if v in triangle)
        for v in points
    }
    needed = (1 << len(target_faces)) - 1
    for group in combinations(points, count):
        touched = 0
        for v in group:
            touched |= incident[v]
        if touched == needed:
            return group
    return None


def side(u, v, w):
    """正数表示点 w 在从 u 指向 v 的直线左侧，零表示在直线上。"""
    return (v[0] - u[0]) * (w[1] - u[1]) - (v[1] - u[1]) * (w[0] - u[0])


def inward_sides(polygon):
    """确认每条边的其余顶点都在同一侧，返回使内部在左侧的各条有向边。"""
    result = []
    for u, v in sides(polygon):
        turns = [side(u, v, w) for w in polygon if w not in (u, v)]
        if min(turns) > 0:
            result.append((u, v))
        elif max(turns) < 0:
            result.append((v, u))
        else:
            raise ValueError("这一块不符合所有内角小于 180 度的条件。")
    return result


def five_camera_cover(points, boundaries):
    """返回逐边检查后的（机位、原边起点、原边终点），用于复算五机位方案。"""
    outer, left_hole, right_hole = boundaries
    left_rim = outer[:7]
    right_rim = [outer[0], *reversed(outer[7:])]
    bridge = [outer[0], left_rim[-1], right_rim[-1]]
    pieces = [[points[v] for v in loop] for loop in (left_rim, right_rim, bridge)]
    if any(not interiors_are_disjoint(a, b) for a, b in combinations(pieces, 2)):
        raise ValueError("左右两块与中央三角形的内部有重叠。")

    # 中央三角形没有孔，公共机位看全对面的原边。
    assignments = [tuple(bridge)]
    for rim, hole in ((left_rim, left_hole), (right_rim, right_hole)):
        rim_lines = inward_sides([points[v] for v in rim])
        hole_lines = inward_sides([points[v] for v in hole])
        if any(side(u, v, points[h]) <= 0 for u, v in rim_lines for h in hole):
            raise ValueError("遮挡物没有严格处在所属区域内部。")
        edges = [*pairwise(rim), *sides(hole)]
        camera_ids = (0, 2, 2, 2, 5, 5, 0, 2, 2, 5, 5)
        for (a, b), i in zip(edges, camera_ids, strict=True):
            camera = rim[i]
            sight = [points[camera], points[a], points[b]]
            # 机位及边的两端在同一凸区域中，因此整块视线都留在本区域。
            # 找到孔的一条边，使三个点都在孔的外侧或这条直线上。
            if not any(all(side(u, v, p) <= 0 for p in sight) for u, v in hole_lines):
                raise ValueError(f"机位 {camera} 对边 {a}—{b} 缺少无遮挡的证明。")
            assignments.append((camera, a, b))

    expected = {edge(a, b) for loop in boundaries for a, b in sides(loop)}
    if {edge(a, b) for _, a, b in assignments} != expected:
        raise ValueError("五台机位的分工没有包括全部原边。")
    return assignments


def main():
    points, boundaries, faces, target_faces = geometry()
    double_area = verify_geometry(points, boundaries, faces, target_faces)
    if first_cover(points, target_faces, 8) is not None:
        raise RuntimeError("出现一组八个顶点碰到全部贴边面。")
    witness = first_cover(points, target_faces, 9)
    if witness is None:
        raise RuntimeError("没有找到九顶点方案。")
    print(f"25 个三角形的内部两两不交，总面积的两倍为 {double_area}。")
    print(f"已检查全部 {comb(23, 8)} 组八顶点选择，每一组均漏掉至少一个贴边三角形。")
    print("一组可行的九个顶点为 " + "、".join(witness) + "。")
    covered = five_camera_cover(points, boundaries)
    cameras = sorted({camera for camera, _, _ in covered})
    print(f"允许视线穿过划分线后，已逐条验证 {len(covered)} 条原边，"
          f"所用的 {len(cameras)} 个机位为 " + "、".join(cameras) + "。")


if __name__ == "__main__":
    main()
