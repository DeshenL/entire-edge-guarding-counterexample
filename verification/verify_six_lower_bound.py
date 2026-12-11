"""用整数运算独立证明指定十五边双孔图的自由机位至少要六台。

每条原边必须从一台相机的位置完整可见。只施加三个必要条件，因此可能多算
一个机位能负责的边，在这种宽松条件下无法使用五台，也足以证明真实下界。
一是机位在边所在直线的可用一侧，或在直线上。二是机位到两个端点的线段
不在内部严格穿过另一条原边。三是在每个端点附近，从端点朝向机位的方向处于
可用的角内。边界、共线和擦过其他顶点全部按宽松侧处理。

上述条件由原顶点两两连成的直线的方向判别决定。对区域内任一机位，它所在的
小块内部或线上小段，各直线的方向判别不变。外框和孔的边也在这些直线上，
所以可用部分的小块或小段有界，其边界含有划分交点。三个必要条件都是闭条件：
已满足时，移向该交点不会丧失原先允许的边。故只查这些交点即可覆盖任意机位
的可能分工。直接以三个整数 (X,Y,W) 表示点 (X/W,Y/W)，且 W 为正；全程不取近似。

只使用原边与顶点。候选点生成、区域内外、视线条件及计数均独立于通用机位求解器。
"""

from itertools import combinations, pairwise
from math import gcd

from rigid_fifteen_example import geometry


def cross(a, b):
    """两点给出它们所在直线，两直线则给出交点，恰好都用这三个整数计算。"""
    x, y, z = a
    u, v, w = b
    return y*w-z*v, z*u-x*w, x*v-y*u


def dot(a, b):
    return a[0]*b[0] + a[1]*b[1] + a[2]*b[2]


def primitive(t):
    """除去公因数，并把最后一个非零分量定为正数，使相同直线或点能去重。"""
    divisor = gcd(*t)
    if next(v for v in reversed(t) if v) < 0:
        divisor = -divisor
    return tuple(v//divisor for v in t)


def ring_location(p, polygon, points, signs):
    """向右作水平射线计数，返回外部 -1、边界 0、内部 1。"""
    x, y, w = p
    inside = False
    for a, b in polygon:
        ax, ay = points[a]
        bx, by = points[b]
        turn = signs[a, b]
        if turn == 0 and (ax*w-x)*(bx*w-x) <= 0 and (ay*w-y)*(by*w-y) <= 0:
            return 0
        if (ay*w > y) != (by*w > y) and (turn > 0) == (by > ay):
            inside = not inside
    return 1 if inside else -1


def possible_views(points, rings):
    vertices = [(*p, 1) for p in points]
    lines = {(a, b): cross(p, q) for a, p in enumerate(vertices)
             for b, q in enumerate(vertices) if a != b}
    distinct = {primitive(l) for l in lines.values()}
    candidates = set(vertices)
    for l, m in combinations(distinct, 2):
        intersection = cross(l, m)
        if intersection[2]:
            candidates.add(primitive(intersection))

    polygons = [list(pairwise([*r, r[0]])) for r in rings]
    walls = [e for polygon in polygons for e in polygon]
    free_sign = {}
    corners = {}
    for ring_id, polygon in enumerate(polygons):
        twice_area = sum(points[a][0]*points[b][1] - points[a][1]*points[b][0]
                         for a, b in polygon)
        inward = (1 if twice_area > 0 else -1) * (1 if ring_id == 0 else -1)
        for i, (a, b) in enumerate(polygon):
            prev = polygon[i-1][0]
            convex = inward * dot(lines[a, b], vertices[prev]) > 0
            corners[a] = ((prev, a), (a, b), convex)
            free_sign[a, b] = inward

    base_signs = [{e: dot(lines[e], p) for e in walls} for p in vertices]
    views = set()
    legal = 0
    for p in candidates:
        signs = {e: dot(l, p) for e, l in lines.items()}
        if ring_location(p, polygons[0], points, signs) < 0 or any(
            ring_location(p, h, points, signs) > 0 for h in polygons[1:]
        ):
            continue
        legal += 1
        correct_side = {e: signs[e] * free_sign[e] >= 0 for e in walls}
        endpoints = set()
        for v, (incoming, outgoing, convex) in corners.items():
            left, right = correct_side[incoming], correct_side[outgoing]
            allowed = left and right if convex else left or right
            if not allowed:
                continue
            if not any(signs[a, b] * base_signs[v][a, b] < 0 and signs[v, a] * signs[v, b] < 0
                       for a, b in walls if v not in (a, b)):
                endpoints.add(v)
        views.add(frozenset(i for i, (a, b) in enumerate(walls)
                            if correct_side[a, b] and a in endpoints and b in endpoints))
    largest = {s for s in views if not any(s < other for other in views)}
    return len(distinct), legal, largest


def verify_groups(groups):
    """分别验证两条七边链的分组证书和整数权重证书。"""
    a = (14, 4, 13, 5, 12, 6, 11)
    b = (3, 8, 2, 9, 1, 10, 0)
    expected = {frozenset(chain[i:i+3]) for chain in (a, b) for i in range(5)}
    expected.update(map(frozenset, [
        (a[0], b[0], b[1]), (a[-1], b[-1], b[-2]), (7, *a[:2]), (7, *a[-2:]), (7, b[0], b[-1])
    ]))
    if groups != expected:
        raise ValueError("最大允许集合与三边分组清单不一致。")
    # 五台若能看完十五条边，每台必须看三条，且互不重复。若短边 7 与 B 两头
    # 同组，两个跨链组都不能再用，剩下七条 A 无法每组三条分完。若短边与 A
    # 某端同组，至少一个跨链组不能再用；B 的七条也不能拆成若干三条，
    # 外加至多一次两条。
    weights = (2, 0, 0, 2, 1, 0, 1, 1, 0, 2, 0, 0, 1, 1, 0)
    sums = {sum(weights[i] for i in s) for s in groups}
    if sum(weights) != 11 or sums != {2, 5}:
        raise ValueError("边的权重与三边组的权重不相符。")
    # 每个三边组除以三余二，五组的权重和应除以三余一。总权重十一却余二。


if __name__ == "__main__":
    points, rings, _ = geometry("six")
    line_count, legal, groups = possible_views(points, rings)
    verify_groups(groups)
    print(f"{line_count} 条不同直线，可用区域内 {legal} 个交点。")
    print("宽松视线条件下，按包含关系最大的允许分工共十五种，每种恰有三条边：")
    for group in sorted(tuple(sorted(s)) for s in groups):
        print(" ", group)
    print("各组三边的权重为 2 或 5，总权重为 11，五个互不重复的三边组不可能覆盖全部边。")
