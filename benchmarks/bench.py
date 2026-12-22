"""Benchmark 8 bảng cho resolution-lab. Chạy: python3 -m benchmarks.bench"""
from collections import Counter
from fractions import Fraction
from itertools import combinations
import random
import time

from resolution.core import (
    affine_plane_3, count_resolutions, find_kirkman, find_resolution,
    first_fit_resolution, fano_plane, greedy_resolution, is_regular,
    latin_cells, latin_squares, pair_degrees, parallel_classes,
    partition_upper_bound, planted_3partite, planted_regular,
    steiner_triple_systems, swap_mix, swap_mix_3partite,
)


def table1():
    print("== Bảng 1: census hệ Steiner triple có nhãn ==")
    for n in (7, 9):
        systems = steiner_triple_systems(n)
        counts = Counter(count_resolutions(s, n) for s in systems)
        print(f"  STS({n}): {len(systems)} hệ, phân phối số resolution {dict(sorted(counts.items()))}")
    pcs = parallel_classes(affine_plane_3(), 9)
    print(f"  AG(2,3): {len(pcs)} lớp song song, mỗi block thuộc đúng "
          f"{Counter(sum(1 for pc in pcs if b in pc) for b in affine_plane_3())} lớp")
    print(f"  Fano STS(7): resolution = {count_resolutions(fano_plane(), 7)} (7 không chia hết cho 3)")


def table2():
    print("== Bảng 2: census Latin square = phân rã transversal (3-partite) ==")
    for q in (2, 3, 4):
        squares = latin_squares(q)
        counts = Counter(count_resolutions(latin_cells(s), 3 * q) for s in squares)
        resolvable = sum(v for k, v in counts.items() if k > 0)
        print(f"  q={q}: {len(squares)} Latin square, resolvable {resolvable} "
              f"({Fraction(resolvable, len(squares))}), phân phối {dict(sorted(counts.items()))}")


def table3():
    print("== Bảng 3: siêu đồ thị 3-đều ngẫu nhiên n=12, trồng resolution rồi swap bảo toàn bậc ==")
    for r in (2, 3, 4):
        row = []
        for swaps in (0, 1, 2, 4, 8, 16, 32):
            ok = tot = 0
            for seed in range(60):
                e = planted_regular(12, r, seed * 100 + r)
                if e is None:
                    continue
                e = swap_mix(e, swaps, seed * 3 + 1)
                tot += 1
                ok += count_resolutions(e, 12) > 0
            row.append(f"swap {swaps}: {ok}/{tot}")
        print(f"  r={r}: " + " | ".join(row))


def table4():
    print("== Bảng 4: 3-partite cân bằng q=4 (mỗi phần 4 đỉnh), trồng + swap giữ phần ==")
    for r in (2, 3, 4):
        row = []
        for swaps in (0, 2, 4, 8, 16, 32):
            ok = tot = 0
            for seed in range(60):
                e = planted_3partite(4, r, seed * 13 + r)
                if e is None:
                    continue
                e = swap_mix_3partite(e, 4, swaps, seed * 7 + 1)
                tot += 1
                ok += count_resolutions(e, 12) > 0
            row.append(f"swap {swaps}: {ok}/{tot}")
        print(f"  r={r}: " + " | ".join(row))


def table5():
    print("== Bảng 5: greedy / first-fit so với oracle chính xác ==")
    squares = latin_squares(4)
    exact = sum(count_resolutions(latin_cells(s), 12) > 0 for s in squares)
    ff = sum(first_fit_resolution(latin_cells(s), 12) for s in squares)
    resolvable = [s for s in squares if count_resolutions(latin_cells(s), 12) > 0]
    greedy = sum(greedy_resolution(latin_cells(s), 12, seed=i)
                 for i, s in enumerate(resolvable[:40]))
    print(f"  Latin q=4 census: exact {exact}/576, first-fit thứ tự hàng {ff}/576, "
          f"greedy 20 restart trên 40 bản resolvable đầu {greedy}/40")
    for swaps in (0, 1, 2, 4):
        tot = ex = gr = f = 0
        for seed in range(40):
            e = planted_regular(12, 3, seed * 100 + 3)
            if e is None:
                continue
            e = swap_mix(e, swaps, seed * 3 + 1)
            tot += 1
            ex += count_resolutions(e, 12) > 0
            gr += greedy_resolution(e, 12, seed=seed)
            f += first_fit_resolution(e, 12)
        print(f"  n=12 r=3 swap {swaps}: exact {ex}/{tot}, greedy {gr}/{tot}, first-fit {f}/{tot}")


def table6():
    print("== Bảng 6: số resolution thật so chặn trên entropy (chia nhóm tuỳ ý) ==")
    cases = [
        ("STS(9) AG(2,3)", affine_plane_3(), 9),
        ("Latin q=3", latin_cells(latin_squares(3)[0]), 9),
        ("Latin q=4 resolvable", latin_cells(
            next(s for s in latin_squares(4) if count_resolutions(latin_cells(s), 12) > 0)), 12),
        ("trồng n=12 r=3", planted_regular(12, 3, 3), 12),
        ("trồng n=12 r=4", planted_regular(12, 4, 4), 12),
    ]
    for name, edges, n in cases:
        per_class = n // 3
        actual = count_resolutions(edges, n)
        bound = partition_upper_bound(len(edges), per_class)
        print(f"  {name}: m={len(edges)}, resolution thật {actual}, "
              f"chặn chia nhóm {bound}, tỉ lệ {actual / bound:.2e}")


def table7():
    print("== Bảng 7: tìm Kirkman STS(15) resolvable bằng backtracking ngẫu nhiên ==")
    for seed in range(3):
        sol, nodes = find_kirkman(seed, node_cap=200_000)
        status = "tìm thấy" if sol else "chạm trần nút"
        extra = ""
        if sol:
            extra = f", kiểm chứng resolution tồn tại: {find_resolution(sol, 15) is not None}"
        print(f"  seed {seed}: {status} sau {nodes} nút{extra}")


def table8():
    print("== Bảng 8: hợp các quỹ đạo cyclic Z_12 (đều, đối xứng, bậc tăng dần) ==")
    orbits = {}
    for a, b in combinations(range(1, 12), 2):
        orb = tuple(sorted({tuple(sorted((i, (i + a) % 12, (i + b) % 12)))
                            for i in range(12)}))
        orbits[orb] = (a, b)
    keys = list(orbits)
    for t in (1, 2, 3):
        ok = tot = 0
        min_pair = []
        rng = random.Random(t)
        for _ in range(20):
            chosen = rng.sample(keys, t)
            e = [x for orb in chosen for x in orb]
            if len(set(e)) < len(e) or not is_regular(e, 12):
                continue
            tot += 1
            ok += find_resolution(e, 12) is not None
            min_pair.append(min(pair_degrees(e, 12)))
        print(f"  t={t} quỹ đạo (bậc {3 * t}, m={12 * t}): resolvable {ok}/{tot}, "
              f"bậc cặp tối thiểu TB {sum(min_pair) / len(min_pair):.2f}")


if __name__ == "__main__":
    t0 = time.time()
    for fn in (table1, table2, table3, table4, table5, table6, table7, table8):
        fn()
    print(f"Tổng thời gian: {time.time() - t0:.1f} giây")
