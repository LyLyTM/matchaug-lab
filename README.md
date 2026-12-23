# matchaug-lab

Phòng thí nghiệm chính xác quy mô nhỏ cho **Matching Augmentation** so với
**cut LP**: cho một matching hoàn hảo miễn phí trên `n = 2k` đỉnh và một tập
link, chọn ít link nhất để đồ thị trở thành 2-liên-thông-cạnh (liên thông và
không cầu). Tái dựng tường minh từ abstract của
[arXiv:2612.37593](https://arxiv.org/abs/2612.37593)
(*A 3/2-Approximation for Matching Augmentation Relative to the Cut LP*,
Morteza Alimi, Tobias Mömke, nộp 22/12/2026).

> Chỉ đọc abstract: thuật toán 3/2 bằng alternating ear kèm lập luận tiết
> kiệm bằng hai matching phụ, cận dưới integrality gap 42/31, gap đúng 4/3
> khi LP có nghiệm tối ưu nửa nguyên, và formalize Lean 4 của tác giả
> **không** được tái lập ở đây. Lab tự dựng lại các đối tượng ở quy mô nhỏ
> và đo chính xác.

## Mô hình

- Matching cố định `M = (0,1), (2,3), ..., (n-2,n-1)`, miễn phí.
- Link là cặp đỉnh không thuộc matching; chọn tập link nhỏ nhất sao cho
  `M ∪ link` liên thông và không có cầu.
- Cut LP chuẩn: `min Σ x_l` với `x(δ(S)) ≥ 2 − |δ_M(S)|` mọi `S ⊆ V`,
  `x ≥ 0`. Chỉ các cắt bị matching cắt tối đa một cạnh mới ràng buộc:
  hợp của các cặp cần 2 link cắt qua, tập tách đúng một cặp cần 1.

## Cách tính chính xác

- **IP**: liệt kê tập con link theo cỡ tăng dần; kiểm chứng chéo bằng
  oracle độc lập (xoá từng cạnh, kiểm tra liên thông).
- **Cut LP**: giải qua bài toán đối ngẫu bằng simplex `Fraction` (quy tắc
  Bland); nghiệm nguyên thuỷ `x` khôi phục từ chi phí rút gọn của biến bù,
  kiểm chứng khả thi hai phía và hai giá trị bằng nhau (chứng chỉ).
- **Heuristic**: greedy phủ cầu, alternating-ear growth (ear qua `t` cặp
  mới tốn `t+1` link), ngưỡng LP `x ≥ 1/2` + sửa greedy, làm tròn ngẫu
  nhiên hoá có sửa; mọi heuristic đều tỉa link thừa trừ ear growth thuần.
- Thư viện chuẩn thuần, không phụ thuộc ngoài.

## Phát hiện chính (benchmark 8 bảng, ~140 giây)

- **Census toàn bộ n=6** (mọi tập link m=6..12, 2.288 instance khả thi):
  integrality gap tối đa đúng **4/3**; phân phối gap: 1 (2.212 instance),
  8/7 (72), 4/3 (đúng 4). Mẫu số lớn nhất trong nghiệm LP của tableau chỉ
  là 1 hoặc 2 ở mọi instance n=6 — nhưng từ n=10 đã xuất hiện nghiệm
  tableau không nửa nguyên (37/38 và 18/19 instance ngẫu nhiên nửa nguyên
  ở n=10, 12), nên tính nửa nguyên không tự động có.
- **Họ hai chu trình chẵn/lẻ** (link tạo chu trình trên đỉnh chẵn và chu
  trình trên đỉnh lẻ): LP = k mọi k; IP = k khi k chẵn, IP = k+1 khi k lẻ,
  gap = (k+1)/k, chạm 4/3 tại k=3 (hai tam giác). Petersen bỏ một matching
  hoàn hảo: IP=6, LP=5, gap 6/5.
- **Instance ngẫu nhiên thưa gần như không có gap**: gap trung bình
  1,000–1,018 (n=8..12), IP − k chỉ nhận 0 hoặc 1 trong mọi mẫu, và
  LP = k đúng ở các instance IP = k — phần vượt của IP được LP "trả"
  một phần. Săn gap bằng local search (đổi một link) đạt 5/4 ở n=8 và
  6/5 ở n=10, đúng mẫu (k+1)/k, không vượt được 4/3 ở quy mô này —
  gadget 42/31 của tác giả cần cấu trúc lớn hơn nhiều.
- **Ear growth ngây thơ phá mốc 3/2**: chọn ear qua nhiều cặp mới nhất
  cho tỉ lệ so LP trung bình 1,44, xấu nhất 1,60 ở n=10, vượt 3/2 ở
  12/36 instance; trên họ hai chu trình ear tốn 2k−2 link so IP = k
  (k chẵn, tỉ lệ → 2). Lý do: ear cỡ t=1 chiếm đa số (76/99 ear ở
  n=10), mỗi ear cộng đúng một link thừa, tổng = k + số ear, trung bình
  ≈ 1,48k — lập luận tiết kiệm bằng matching phụ trong abstract là chi
  tiết chịu lực, không phải ý tưởng ear tự nó.
- **Ngưỡng LP và làm tròn ngẫu nhiên hoá tốt hơn hẳn**: tỉ lệ so LP
  trung bình 1,014–1,027, xấu nhất 1,20 (n=10) và 1,077 (n=12); greedy
  phủ cầu trung bình 1,19–1,23, xấu nhất chạm 1,50.
- **Cấu trúc LP**: số cắt ràng buộc 15/39/95/223/511 tại n=6..14
  (2^(k−1)−1 cắt rhs=2 cộng k·2^(k−1) cắt rhs=1); nghiệm tối ưu thưa
  (support ≈ k + 0,5), gần như mọi cắt đơn điểm đều chặt (9,5–10/10 ở
  n=10) — LP ≥ k từ các cắt đơn điểm là cận gần như quyết định.
- **Mật độ giết gap**: n=10, m ≥ 17 link ngẫu nhiên thì gap = 1 ở mọi
  mẫu; gap chỉ sống ở vùng thưa m ≈ 1,2k–1,4k nơi tính khả thi cũng
  mong manh (13–28/30 instance khả thi).

## Chạy

```bash
python3 -m unittest discover -s tests   # 21 test, ~14 giây
python3 -m benchmarks.bench             # 8 bảng, ~140 giây
```

## English summary

Exact small-scale lab for matching augmentation vs the cut LP,
reconstructed from the abstract of arXiv:2612.37593 only (the authors'
3/2 ear algorithm with its two-matching saving argument, the 42/31 gap
lower bound, and the Lean 4 formalisation are not reproduced). Integral
optima by subset enumeration cross-checked with an edge-removal oracle;
the cut LP solved exactly through its dual with a Fraction simplex and
a two-sided feasibility certificate. Findings: exhaustive n=6 census
(2,288 feasible instances) has max integrality gap exactly 4/3 with
only denominators 1–2, while non-half-integral tableau optima already
appear at n=10; the even/odd two-cycle family has gap (k+1)/k for odd
k; random sparse instances have mean gap 1.000–1.018 and local search
only reaches (k+1)/k; naive alternating-ear growth breaks the 3/2
bound (mean ratio 1.44 vs LP, worst 1.60, up to 2k−2 links on the
two-cycle family) because t=1 ears dominate, whereas LP threshold /
randomised rounding stay within mean 1.014–1.027 of the LP.

## Giấy phép

MIT — xem `LICENSE`.
