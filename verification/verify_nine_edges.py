"""核验三角形外框、两个三角形遮挡物的整边可见性。

机位允许落在边界上。“看全一条边”要求同一机位到这条边每一点的
视线都处在可通视区域内，允许沿边观察。只使用 Python 标准库。

把外框内、两个遮挡物以外的区域用原顶点分成 11 个三角形。
每条原边恰邻一个小三角形，两个不同的原边不可能属于同一个小三角形。
剩下两个小三角形各从三条边界取一个顶点。任意两个不同边界之间的
连线若用作划分的边，一定由两个小三角形共用。

程序枚举每条原边所邻的第三个顶点，只用上述必要条件筛选。
留下的记录可能无法实际画出，但包含所有真实摆法。
若九个贴边小三角形各自包含选中的三个机位之一，九条原边便各由一台看全。
"""

from collections import Counter
from itertools import combinations, pairwise


BOUNDARIES = ((0, 1, 2), (3, 4, 5), (6, 7, 8))
CAMERA_CHOICES = tuple(frozenset(c) for c in combinations(range(9), 3))


def edge(a, b):
    """同一条连线从两端记下时使用相同的表示。"""
    return (a, b) if a < b else (b, a)


def boundary_face_choices():
    """列出每条原边可能搭配的六个第三顶点，以及由此产生的两条内部连线。"""
    choices = []
    for boundary in BOUNDARIES:
        other_vertices = sorted(set(range(9)).difference(boundary))
        for a, b in pairwise((*boundary, boundary[0])):
            choices.append([
                (frozenset((a, b, c)), edge(a, c), edge(b, c))
                for c in other_vertices
            ])
    return choices


def check_class(second_face, choices):
    usage = Counter()
    for face in ((0, 3, 6), second_face):
        for a, b in combinations(face, 2):
            usage[edge(a, b)] += 1

    boundary_faces = []
    checked = 0
    least_solutions = len(CAMERA_CHOICES)

    def assign_face(index):
        nonlocal checked, least_solutions
        if index == len(choices):
            if 1 in usage.values():
                return
            solutions = sum(
                all(not cameras.isdisjoint(face) for face in boundary_faces)
                for cameras in CAMERA_CHOICES
            )
            if solutions == 0:
                raise RuntimeError(f"有一条记录找不到三个机位：{second_face}, {boundary_faces}")
            checked += 1
            least_solutions = min(least_solutions, solutions)
            return

        for face, first_line, second_line in choices[index]:
            # 一条内部连线最多贴着两个小三角形，超过就不可能来自真实摆法。
            if usage[first_line] >= 2 or usage[second_line] >= 2:
                continue
            usage[first_line] += 1
            usage[second_line] += 1
            boundary_faces.append(face)
            assign_face(index + 1)
            boundary_faces.pop()
            usage[second_line] -= 1
            usage[first_line] -= 1

    assign_face(0)
    return checked, least_solutions


def main():
    choices = boundary_face_choices()
    # 第一个不贴原边的小三角形固定为 (0, 3, 6)。交换边界的名字与各自顶点的
    # 编号，第二个小三角形只剩以下三类，分别与第一个有两个、一个、零个共顶点。
    total = 0
    for second_face in ((1, 3, 6), (1, 4, 6), (1, 4, 7)):
        checked, least = check_class(second_face, choices)
        shared = len(set(second_face).intersection((0, 3, 6)))
        if not checked:
            raise RuntimeError(f"共有 {shared} 个顶点的一类没有产生记录。")
        print(f"共有 {shared} 个顶点：{checked} 条记录，每条至少有 {least} 组三机位。")
        total += checked
    print(f"全部 {total} 条记录均已覆盖九个贴边小三角形。")


if __name__ == "__main__":
    main()
