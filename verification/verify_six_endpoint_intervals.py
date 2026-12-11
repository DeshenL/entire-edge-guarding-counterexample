"""用端点视线的区间并集独立验证：这一张十五边双孔图恰好需要六个自由机位。

看全某条原边的必要条件是同时看见它的两个端点，而且机位在该边朝向可用区域的
闭半平面内。后一条件来自边中点附近：机位若严格在反侧，向中点接近的那一小段
视线就进入墙外或孔内。这里只查必要条件，容许某些实际上看不全整边的位置通过。

有限化。连接任意两个原顶点所得到的全部直线把平面切分成开小块、开线段和交点。
在任一小块内，点 P 向固定顶点 V 移动视线时，穿过的划分边及先后次序不变。
增减一次穿越须让 P 越过该边的支撑直线，或让 PV 经过边的端点。两次穿越互换
次序须经过划分边相交的顶点。所有这些直线都参加了切分。在开线段上同理；
如果 PV 始终沿着某条划分边，沿线各顶点与 P 的前后关系也在分割交点之间不变。
因此，固定顶点是否可见、任一原边的半平面条件是否成立，在每个小块或开线段
上恒定。这里可放机位的区域有界，边界支撑直线都参加切分。每个可用的小块或
开线段闭包都有交点。把机位移到这样一个交点，原来可见的顶点仍可见，因为闭
区域内线段的极限仍在区域内；闭半平面条件也保持。所以检查可用区内所有交点，
就能为任意自由机位提供一个至少同样宽松的可见边集。

视线检查。把从机位到目标顶点的线段参数化为 0 至 1。每个闭三角形截得一个
闭区间（也可能是单点或空集），17 个闭区间的并包含整个 [0,1] 才看得到目标。
公共边、擦角和沿边情形均允许。全部计算采用整数和精确分数。

编号从 0 起，沿外框、第一孔、第二孔依次编号。每个机位在必要条件下至多领
三条边。所有可能的三边组都有权重和 2 或 5，而十五条边权重合计 11。若五台
够用，就必须每台领三条、各组不重叠，总权重应为 10 加 3 的某个倍数，矛盾。
"""

from fractions import Fraction
from itertools import combinations
from math import gcd

from rigid_fifteen_example import geometry, verify
from verify_strip_obstruction import sides


WEIGHTS = (2, 0, 0, 2, 1, 0, 1, 1, 0, 2, 0, 0, 1, 1, 0)
SIX_VERTICES = (0, 1, 2, 5, 8, 12)


def cross(a, b):
    """三个整数表示点或直线。两点作此运算得到直线，两条直线作此运算得到交点。"""
    return (a[1]*b[2] - a[2]*b[1], a[2]*b[0] - a[0]*b[2], a[0]*b[1] - a[1]*b[0])


def dot(a, b):
    return a[0]*b[0] + a[1]*b[1] + a[2]*b[2]


def normalize_point(p):
    """整数三元组 (x,y,w) 表示平面点 (x/w,y/w)，统一到 w 为正的最简表示。"""
    scale = gcd(*p)
    if p[2] < 0:
        scale = -scale
    return tuple(x//scale for x in p)


def triangle_planes(triangle):
    a, b, c = triangle
    lines = [cross(a, b), cross(b, c), cross(c, a)]
    orientation = dot(lines[0], c)
    if not orientation:
        raise ValueError("某个划分面退化。")
    if orientation < 0:
        return [tuple(-x for x in line) for line in lines]
    return lines


def intersections(vertices, triangles):
    lines = [cross(a, b) for a, b in combinations(vertices, 2)]
    points = set(vertices)
    for first, second in combinations(lines, 2):
        p = cross(first, second)
        if p[2]:
            points.add(normalize_point(p))
    return [p for p in points if any(all(dot(s, p) >= 0 for s in t) for t in triangles)]


def covered_segment(at_camera, camera_w, at_vertex):
    """逐三角形求截段，再合并；线段两端处的半平面取值需使用相同分母。"""
    intervals = []
    for start, end in zip(at_camera, at_vertex):
        low, high = 0, 1
        for a, value in zip(start, end):
            b = camera_w * value
            if a < 0 and b < 0:
                break
            if a < 0:
                low = max(low, Fraction(a, a-b))
            elif b < 0:
                high = min(high, Fraction(a, a-b))
        else:
            if low <= high:
                intervals.append((low, high))
    reached = 0
    for low, high in sorted(intervals):
        if low > reached:
            return False
        reached = max(reached, high)
    return reached == 1


def verify_bound():
    verify("six")
    points, rings, faces = geometry("six")
    vertices = [(*p, 1) for p in points]
    triangles = [triangle_planes([vertices[i] for i in t]) for t in faces]
    at_vertices = [[[dot(s, p) for s in t] for t in triangles] for p in vertices]
    edges = [e for r in rings for e in sides(r)]
    inward_lines = []
    for a, b in edges:
        face, = (f for f in faces if a in f and b in f)
        if set(face).isdisjoint(SIX_VERTICES):
            raise ValueError("六个指定顶点有漏边。")
        c, = set(face)-{a, b}
        line = cross(vertices[a], vertices[b])
        inward_lines.append(line if dot(line, vertices[c]) > 0 else tuple(-x for x in line))
    candidates = intersections(vertices, triangles)
    groups = set()
    for p in candidates:
        at_camera = [[dot(s, p) for s in t] for t in triangles]
        seen = [covered_segment(at_camera, p[2], end) for end in at_vertices]
        group = frozenset(j for j, (a, b) in enumerate(edges)
                          if seen[a] and seen[b] and dot(inward_lines[j], p) >= 0)
        groups.add(group)
    largest = sorted(tuple(sorted(g)) for g in groups if not any(g < h for h in groups))
    if max(map(len, largest)) != 3 or sum(WEIGHTS) != 11:
        raise ValueError("至多三边或总权重检查失败。")
    for g in largest:
        if len(g) == 3 and sum(WEIGHTS[i] for i in g) not in (2, 5):
            raise ValueError(f"存在权重不合的三边组合 {g}。")
    return len(candidates), len(groups), largest


if __name__ == "__main__":
    n, m, largest = verify_bound()
    print(f"可用直线交点 {n} 个，端点和朝向可通过的边集有 {m} 种。")
    for group in largest:
        print(f"  {group}，权重和 {sum(WEIGHTS[j] for j in group)}")
    print("任意机位至多看全三边，五组三边的总权重与 11 不合，至少需要六台。")
    print(f"在原顶点 {SIX_VERTICES} 放置六台，每条原边均由其贴边三角形的一个顶点看全。")
