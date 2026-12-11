"""复核十五边双孔图的三角划分。十八条内部连线中的任何一条都无法单独替换。

替换一条内部连线，是把相邻两个三角形所拼成的四边形改用另一条对角线划分。
这要求两条对角线在各自内部相交。这里的每一处四边形都有一个内角大于 180 度。
程序用整数核验图形及内部连线。选点碰到贴边三角形与机位实际能看全哪些边
是两个不同的条件，本文件只核验前者及给定划分。
默认三圈边数为 5、5、5。其他实例有相同的三角面编号，可分别用其三圈作外框。
--shape=447、447b、744 依次选第一圈四边形、第二圈四边形或第三圈七边形作外框。
447r 同样以第一圈作外框，具有 verify_remaining_rims.py 得到的最后一种阻挡方向。
six 把 447r 的 13 号顶点纵坐标从 792 改为 754；这张图需要六台自由摆放的相机。
"""

from argparse import ArgumentParser
from collections import defaultdict
from itertools import combinations

from verify_edge_visibility import location
from verify_nine_edges import edge
from verify_strip_obstruction import first_cover, interiors_are_disjoint, side, sides, twice_area


SHAPES = ("555", "447", "447b", "744", "447r", "six")


def geometry(shape="555"):
    """返回按顶点编号排列的整数坐标、外框与两个孔的编号、全部三角形的编号。"""
    if shape in ("447", "447b", "744", "447r", "six"):
        loops = [list(range(4)), list(range(4, 8)), list(range(8, 15))]
        configurations = {
            "447": (0, [(75, 213), (0, 0), (504, 0), (0, 504), (102, 362),
                        (311, 138), (93, 216), (84, 120), (18, 437), (435, 68),
                        (49, 1), (29, 78), (131, 151), (246, 160), (429, 72)]),
            "447r": (0, [(0, 410), (100, 0), (0, 2537), (-100, 0), (-53, 420),
                         (-34, 572), (34, 572), (53, 420), (-88, 86), (-68, 802),
                         (68, 802), (88, 86), (59, 439), (0, 792), (-59, 439)]),
            "447b": (1, [(105, 57), (129, 242), (96, 349), (145, 278), (0, 0),
                         (504, 0), (0, 504), (96, 112), (307, 15), (32, 463),
                         (107, 306), (116, 149), (14, 449), (16, 487), (407, 1)]),
            "744": (2, [(48, 59), (4, 49), (5, 19), (3, 49), (1, 121),
                        (84, 42), (104, 21), (58, 47), (5, 95), (0, 0),
                        (12, 39), (26, 52), (86, 31), (127, 0), (0, 127)]),
        }
        outer, points = configurations["447r" if shape == "six" else shape]
        if shape == "six":
            points[13] = (0, 754)
        rings = [loops[outer], *(r for i, r in enumerate(loops) if i != outer)]
        faces = [
            [0, 4, 8], [0, 7, 11],
            [0, 4, 7],
            [4, 8, 14], [4, 14, 5], [5, 14, 13], [5, 13, 6],
            [6, 13, 12], [6, 12, 7], [7, 12, 11],
            [8, 0, 3], [8, 3, 9], [9, 3, 2], [9, 2, 10],
            [10, 2, 1], [10, 1, 11], [11, 1, 0],
        ]
        return points, rings, faces
    if shape != "555":
        raise ValueError("布局类型须为 " + "、".join(SHAPES) + "。")
    points = [
        (2, 10), (0, 0), (6, 2), (32, 0), (0, 32),
        (3, 21), (12, 10), (15, 3), (4, 2), (2, 5),
        (1, 27), (13, 18), (26, 1), (18, 5), (8, 15),
    ]
    rings = [list(range(5)), list(range(5, 10)), list(range(10, 15))]
    faces = [
        [0, 5, 10], [2, 7, 12],
        [0, 5, 9], [0, 9, 1], [1, 9, 8], [1, 8, 2], [2, 8, 7],
        [5, 10, 14], [5, 14, 6], [6, 14, 13], [6, 13, 7], [7, 13, 12],
        [10, 0, 4], [10, 4, 11], [11, 4, 3], [11, 3, 12], [12, 3, 2],
    ]
    return points, rings, faces


def verify(shape="555"):
    points, rings, faces = geometry(shape)
    loops = [[points[v] for v in r] for r in rings]
    rim = {edge(a, b) for r in rings for a, b in sides(r)}
    if len(set(points)) != 15 or len(rim) != 15:
        raise ValueError("边界顶点重合或边数不符。")
    for hole, other in ((loops[1], loops[2]), (loops[2], loops[1])):
        if any(location(p, loops[0]) != 1 or location(p, other) != -1 for p in hole):
            raise ValueError("孔的位置不符合要求。")
    if any(side(r[i-1], r[i], r[(i+1) % len(r)]) == 0 for r in loops for i in range(len(r))):
        raise ValueError("一圈边界中有连续三个共线顶点。")

    # 将同一条公共边两侧的第三顶点分别记下来。
    opposite = defaultdict(list)
    for u, v, w in faces:
        for a, b, c in ((u, v, w), (v, w, u), (w, u, v)):
            opposite[edge(a, b)].append(c)
    if not rim.issubset(opposite) or any(len(xs) != (1 if e in rim else 2)
                                         for e, xs in opposite.items()):
        raise ValueError("某条边两侧的三角形数目不对。")
    for (a, b), (c, d) in combinations(opposite, 2):
        p, q, u, v = [points[i] for i in (a, b, c, d)]
        if side(p, q, u) * side(p, q, v) < 0 and side(u, v, p) * side(u, v, q) < 0:
            raise ValueError("两条划分边在各自内部相交。")
        for i, j, k in ((a, b, c), (a, b, d), (c, d, a), (c, d, b)):
            if k not in (i, j) and location(points[k], [points[i], points[j]]) == 0:
                raise ValueError("划分边穿过了另一个顶点。")

    triangles = [[points[v] for v in f] for f in faces]
    if any(not interiors_are_disjoint(a, b) for a, b in combinations(triangles, 2)):
        raise ValueError("两个三角形的内部相交。")
    double_area = twice_area(points, rings[0]) - sum(twice_area(points, r) for r in rings[1:])
    areas = [twice_area(points, f) for f in faces]
    if min(areas) <= 0 or sum(areas) != double_area:
        raise ValueError("三角形有退化，或面积总和与自由区域不等。")

    products = {}
    for (a, b), pair in opposite.items():
        if len(pair) == 1:
            continue
        c, d = pair
        u, v, p, q = [points[i] for i in (a, b, c, d)]
        if side(u, v, p) * side(u, v, q) >= 0:
            raise ValueError("相邻三角形不在公共边两侧。")
        products[a, b] = side(p, q, u) * side(p, q, v)
    if len(products) != 18 or min(products.values()) <= 0:
        raise ValueError("有内部连线可能被替换，或四个相关顶点存在退化。")

    targets = [f for f in faces if any(edge(a, b) in rim for a, b in sides(f))]
    if len(targets) != 15 or first_cover(range(15), targets, 5) is not None:
        raise ValueError("十五个贴边面的选点结论与预期不符。")
    if first_cover(range(15), targets, 6) is None:
        raise ValueError("未找到能碰到所有贴边三角形的六个顶点。")
    return double_area, products


if __name__ == "__main__":
    parser = ArgumentParser(description="检查两孔十五边图的三角划分及不可替换的内部连线。")
    parser.add_argument("--shape", choices=SHAPES, default="555", help="选取边界形状和外框，默认三圈各有五条边。")
    area, signs = verify(parser.parse_args().shape)
    print(f"十七个三角形的内部两两不交，面积总和的两倍为 {area}。")
    print(f"十八条内部连线全部不能单独替换，左右方向判别乘积的最小值为 {min(signs.values())}。")
    print("只按顶点是否属于贴边三角形来选点，最少需要六个顶点。")
