# resolution-lab — hệ Steiner ngẫu nhiên thì resolvable, siêu đồ thị đều ngẫu nhiên thì không

Mô phỏng chính xác quy mô nhỏ cơ chế của **Resolutions of random designs
and regular hypergraphs** ([arXiv:2612.35504](https://arxiv.org/abs/2612.35504),
nộp 21/12/2026). Chỉ đọc abstract nên đây là **tái dựng tường minh**,
không phải tái lập bài báo: các định lý tiệm cận được thay bằng census
vét cạn và mô hình ngẫu nhiên có seed cố định ở quy mô nhỏ nhất mà hiện
tượng đã lộ rõ.

Một **resolution** của siêu đồ thị là cách phân hoạch tập cạnh thành các
**perfect matching** (lớp song song). Abstract báo cáo: hầu hết hệ
Steiner `S(t,k,n)` với `2 <= t < k < 2t` là resolvable (đặc biệt hệ
Steiner triple `n ≡ 3 (mod 6)`, giả thuyết Ferber–Kwan), mảng trực giao
ngẫu nhiên phân rã thành transversal, điều kiện Dirac theo bậc tối
thiểu là sắc tiệm cận cho siêu đồ thị đều, và số resolution khớp chặn
trên entropy tới thừa số `exp(o(m))`.

## Mô hình

- **Census chính xác**: mọi hệ Steiner triple có nhãn `STS(7)` và
  `STS(9)` bằng exact cover; mọi Latin square `q = 2, 3, 4` (ô của Latin
  square là siêu đồ thị 3-partite cân bằng, transversal = perfect
  matching). Số resolution đếm bằng backtracking phá đối xứng lớp.
- **Trồng + swap**: siêu đồ thị 3-đều `n = 12` bắt đầu từ hợp các lớp
  song song ngẫu nhiên (resolvable theo xây dựng), rồi áp swap bảo toàn
  bậc chính xác từng đỉnh để phá resolution đã trồng; tương tự cho
  3-partite cân bằng `q = 4` với swap giữ phần.
- **Cyclic**: hợp `t` quỹ đạo của `Z_12` tác động lên bộ ba — đều và đối
  xứng hoàn hảo, bậc tăng theo `t`.
- **Kirkman**: tìm `STS(15)` resolvable bằng backtracking ngẫu nhiên xây
  từng lớp song song, trần 200.000 nút.
- Thư viện chuẩn thuần; tỉ lệ census là `Fraction` chính xác, mô hình
  ngẫu nhiên ghi rõ mẫu số và seed.

## Phát hiện chính (benchmark 8 bảng, ~19 giây)

- **STS(9): 840/840 hệ có nhãn đều resolvable, và mỗi hệ có đúng 1
  resolution.** Census đầy đủ: 840 hệ, phân phối số resolution
  `{1: 840}` — ở `n = 9` mọi hệ đều là mặt phẳng affine `AG(2,3)`, 4 lớp
  song song, mỗi block thuộc đúng 1 lớp. Đây là dạng hữu hạn nhỏ nhất
  của "hầu hết STS resolvable": tại đây là *tất cả*, nhưng resolution
  duy nhất chứ không hề dồi dào. `STS(7)` (30 hệ Fano) có 0 resolution
  vì 7 không chia hết cho 3.
- **Latin square: `q = 2` không bao giờ, `q = 3` luôn luôn, `q = 4` đúng
  1/4.** Census: `q = 2` 0/2, `q = 3` 12/12 với đúng 1 phân rã
  transversal, `q = 4` 144/576 resolvable và mỗi bản resolvable có đúng
  2 phân rã. Cấu trúc 3-partite + bậc cặp bằng 1 (mỗi cặp hàng–cột,
  hàng–ký hiệu, cột–ký hiệu đúng một ô) chưa đủ bảo đảm ở `q = 4`.
- **Siêu đồ thị đều ngẫu nhiên thưa gần như không bao giờ resolvable —
  một swap đã giết quá nửa.** `n = 12`, trồng resolution rồi swap bảo
  toàn bậc: `r = 4` resolvable 43/43 → 18/43 sau 1 swap → 7/43 sau 2 →
  1/43 sau 4 → 0/43 từ 16 swap. `r = 3`: 47/47 → 19/47 → 11/47 → 2/47.
  `r = 2` bền nhất (54/54 → 30/54 → 7–10/54) nhưng vẫn sụp. Tính đều
  đơn thuần không tạo resolution; cái làm hệ Steiner đặc biệt là bậc
  cặp đúng 1 khắp nơi, còn điều kiện Dirac trong abstract cần bậc tối
  thiểu *lớn* (dày), không phải chỉ đều.
- **3-partite bền hơn hẳn siêu đồ thị thường cùng bậc.** `q = 4`,
  `r = 4`: 15/15 → 6/15 sau 2 swap → 4/15 sau 32 swap (so 0/43 ở mô
  hình thường `r = 4`); `r = 2` giữ 13–24/49 ở mọi mức swap. Ràng buộc
  phần loại bỏ nhiều vật cản cục bộ.
- **Khó ở tồn tại, không khó ở tìm.** Khi resolution tồn tại, thuật toán
  tham lam gần như luôn thấy: greedy 20 restart thành công 40/40 bản
  Latin `q = 4` resolvable đầu tiên, và khớp oracle chính xác ở mọi mức
  swap của `n = 12, r = 3` (31/31, 13/13, 6/6, 1/1). First-fit theo thứ
  tự hàng trên census Latin `q = 4` thành công đúng 144/576 — bằng đúng
  số bản resolvable, tức không trượt một bản nào có nghiệm.
- **Chặn trên entropy ở quy mô nhỏ lỏng tới nhiều bậc độ lớn.** Số cách
  chia nhóm tuỳ ý so số resolution thật: STS(9) 1 so 15.400; Latin
  `q = 4` resolvable 2 so 2.627.625; bản trồng `n = 12, r = 4` có đúng
  1 resolution (chính bản đã trồng) so chặn 2.627.625. Khớp entropy của
  abstract là hiện tượng tiệm cận của chế độ dày/có cấu trúc thiết kế,
  không thấy gì ở quy mô này.
- **Đối xứng + bậc tăng không đơn điệu cứu được.** Hợp quỹ đạo cyclic
  `Z_12`: bậc 3 resolvable 9/20, bậc 6 chỉ 4/20, bậc 9 là 7/20. Bậc cặp
  tối thiểu vẫn 0–0,25: xa chế độ Dirac, và thêm cạnh đối xứng có thể
  *giảm* khả năng resolvable.
- **Kirkman `STS(15)` tồn tại nhưng tìm ngẫu nhiên thì khó.** Backtracking
  xây từng lớp song song: seed 2 tìm thấy sau 127.449 nút (kiểm chứng
  lại resolution tồn tại), seed 0 và 1 chạm trần 200.000 nút. Tồn tại
  theo định lý không đồng nghĩa dễ tìm bằng tìm kiếm mù.

## Chạy

```bash
python3 -m unittest discover -s tests   # 18 test
python3 -m benchmarks.bench             # 8 bảng, ~19 giây
```

## Giới hạn

Chỉ đọc abstract; không tái lập chứng minh hay hằng số tiệm cận nào.
Census dừng ở `STS(9)` / Latin `q = 4`; `STS(15)` chỉ tìm một bản
Kirkman chứ không đếm. Mô hình swap là proxy cho "siêu đồ thị đều ngẫu
nhiên", không phải phân phối đều trên mọi siêu đồ thị đều; chế độ Dirac
dày (bậc cặp tối thiểu lớn) chưa chạm tới vì bộ giải chính xác nổ ở
`m >= 36` cạnh dày — đó là việc của v0.2.

## English summary

Exact small-scale study of hypergraph resolutions (partition into
perfect matchings), after arXiv:2612.35504 (abstract only, explicit
reconstruction). Census: all 840 labelled STS(9) are resolvable with
exactly one resolution; Latin squares decompose into transversals
0/2 (q=2), 12/12 (q=3), and exactly 144/576 with two decompositions
each (q=4). In contrast, sparse random 3-regular hypergraphs on 12
vertices almost never have a resolution: one degree-preserving swap
destroys over half of planted resolutions, and 16 swaps destroy all
43/43 at degree 4 — regularity alone is not enough, unlike the
pair-degree-1 structure of Steiner systems. Balanced 3-partite models
are far more resilient. When a resolution exists, greedy search finds
it essentially always (first-fit matches the exact oracle on the whole
q=4 census); the difficulty is existence, not search. The entropy
upper bound is loose by orders of magnitude at this scale, cyclic
symmetry does not monotonically help, and a Kirkman STS(15) is found
only after ~127k backtracking nodes. Standard library only, 18 tests,
8 benchmark tables.
