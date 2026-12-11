# A two-hole counterexample for entire-edge guarding

**Author** Deshen Li (李德深)

A polygonal domain with two holes and fifteen boundary edges requires **six point guards** when each edge must be visible in its entirety from a single guard. Guards may stand anywhere in the closed domain, including on its boundary. The example contradicts the bound of five predicted by Aldo Laurentini's conjecture. Laurentini's general upper bound gives six for these parameters, so the exact worst case is six. [Original paper, Section 3.2](https://cgvg.polito.it/Articles/GuardingTheWalls.pdf#page=8)

## Manuscript

The research manuscript gives all fifteen vertex coordinates, a six-guard placement, and a proof that five guards cannot suffice. Its geometric check uses exact integer arithmetic. It covers guards at any location, including positions where a sightline passes through a boundary vertex. [Read the manuscript](paper/manuscript.pdf) · [LaTeX source](paper/manuscript.tex)

The citation information is in [CITATION.cff](CITATION.cff).

## Reproduce the result

With Python 3.10 or later, run the following command from the repository directory. It uses only the Python standard library.

```sh
python -B verification/reproduce_six_camera_paper.py
```

The program checks the domain and the six-guard placement. It enumerates a finite set of positions that suffices for the lower bound, cross-checks the fifteen attainable triples of edges, and verifies the counting argument that excludes five guards.

## 中文简介

这个反例由一个外框和两个遮挡孔组成，共十五条边。每条边都必须由同一台相机从头看到尾。即使允许相机在可用区域及其边界上自由摆放，五台也无法看全，六台恰好够用。英文稿附有完整坐标和证明，运行上面的命令即可复算。
