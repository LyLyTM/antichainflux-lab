# antichainflux-lab

**Đếm antichain trong `[t]^n` và flux qua down-set** — phòng thí nghiệm
**exact**, thư viện chuẩn Python thuần.

> English summary: exact laboratory on counting antichains in `[t]^n`
> (Ashkenazi, arXiv:2612.40703, abstract only). `alpha([t]^n)` is the
> number of antichains (equivalently down-sets) and `ell` the size of a
> largest one; the author claims `log2 alpha = (1 + 2^{-Theta(n)}) ell`
> for `t >= e^{theta n}`, via a flow with at most `ell` units leaving
> any down-set and normalized-matching weights `O(1/n)` near the middle.
> This lab computes `alpha` exactly (memoised branching on a maximal
> element: `[2]^6 = 7,828,354`, `[3]^4 = 17,792,748`; MacMahon for
> `n = 3`, binomial for `n = 2`, cross-checked), censuses all down-sets
> up to `[4]^3` (232,848), and measures two explicit flows. Findings:
> the ratio `log2 alpha / ell` is driven by which parameter grows —
> `n = 2, t -> infinity` tends to 2, `n = 3, t -> infinity` stays near
> 1.49–1.50, `t = 2, n` growing falls toward 1 (1.145 at `n = 6`); a
> typical antichain has size about `0.45–0.50 ell`, concentrated on the
> middle ranks; the unweighted boundary of a down-set averages
> `1.7–2.4 ell`, so weighting is load-bearing. Both natural flows —
> maximal-chain flow and normalized-matching flow (exact rational
> transportation per rank pair), each scaled by `ell` — have outflow
> *exactly* `ell` from every proper nonempty down-set (census-verified;
> telescoping proof in the code), so the flux bound is saturated
> everywhere and the real content is the weight profile: an arbitrary
> transportation solution concentrates weight 1 on a middle edge, but
> after symmetrising over coordinate permutations the largest middle
> weight is at most `2/n` in every case tested (equality at
> `[2]^6, [3]^4, [3]^6, [4]^4`), while the maximal-chain flow's middle
> weight exceeds 1 once `t >= 3, n >= 4` and grows to `376/231` at
> `[3]^6`. For Boolean `[2]^n` the symmetrised normalized-matching
> flow equals the maximal-chain flow exactly.

## Nguồn cảm hứng và phạm vi

Bài báo: *Counting antichains in `[t]^n` by flux, for large `t`* (Rotem
Ashkenazi, arXiv:2612.40703, nộp 24/12/2026). Lab này **chỉ đọc
abstract**, không đọc toàn văn và không chạy ancillary code. Abstract
định nghĩa `alpha([t]^n)` là số antichain trong
`[t]^n = {0, ..., t-1}^n` với thứ tự từng tọa độ, `ell` là cỡ antichain
lớn nhất, và khẳng định `log2 alpha = (1 + 2^{-Theta(n)}) ell` khi
`t >= e^{theta n}`, cải thiện sai số tương đối cho mọi `n, t >= 2`, mô
tả cỡ/hình dạng antichain điển hình khi `t` lớn; phương pháp là một flow
trên `[t]^n` mà tối đa `ell` đơn vị rời bất kỳ down-set nào, với trọng
số normalized matching gần giữa là `O(1/n)` đều theo `t` (khẳng định của
tác giả; lab không tái lập chứng minh, construction flow gốc và chế độ
tiệm cận cần toàn văn).

Lab tự định nghĩa hai flow tường minh để đo: **maximal-chain flow**
(cạnh phủ mang `ell` × tỉ lệ maximal chain qua nó) và
**normalized-matching flow** (mỗi đỉnh hạng `r` có tổng trọng số vào/ra
đúng `ell/|L_r|`, dựng từng cặp hạng bằng bài toán vận tải hữu tỉ exact
qua max-flow tự viết), cùng bản **đối xứng hoá** của flow thứ hai theo
hoán vị tọa độ. `alpha` tính exact bằng branching có memo trên phần tử
cực đại của poset còn lại; `n = 2` dùng `C(2t, t)`, `n = 3` dùng công
thức tích MacMahon (plane partition trong hộp `t×t×t`), cả hai đối
chiếu với branching ở cỡ nhỏ.

## Phát hiện chính

- **Tỉ số `log2 alpha / ell` phụ thuộc tham số nào lớn.** `n = 2`:
  tỉ số → 2 (`[20]^2`: 1,850; `[40]^2`: 1,913) vì `alpha = C(2t, t)`,
  `ell = t`. `n = 3`: tỉ số đứng quanh 1,49–1,50 tới `t = 10`
  (MacMahon so `ell ~ 3t²/4`). `t = 2`, `n` tăng: tỉ số rơi về 1
  (`[2]^4` 1,232; `[2]^5` 1,289; `[2]^6` 1,145 với
  `alpha = 7.828.354`, `ell = 20`). `[3]^4`: `alpha = 17.792.748`,
  `ell = 19`, tỉ số 1,268. Chế độ bài báo (`t` mũ theo `n`) nằm ngoài
  tầm census exact ở đây — lab chỉ ghi các lát cắt đo được.
- **Antichain điển hình cỡ ~`ell/2`, nằm ở hạng giữa.** Census đầy đủ:
  cỡ trung bình `0,450 ell` (`[2]^4`), `0,468 ell` (`[2]^5`),
  `0,482 ell` (`[3]^3`), `0,485 ell` (`[4]^3`, 232.848 down-set), đúng
  `0,5 ell` khi `n = 2`. Hồ sơ hạng trung bình tập trung mạnh: `[4]^3`
  hai hạng giữa (12+12 đỉnh) chứa trung bình 4,36 trong 5,82 phần tử
  cực đại. Antichain mà mọi phần tử cực đại nằm trong (các) hạng lớn
  nhất chiếm 13,0% (`[3]^3`, đúng một hạng lớn nhất: 127/980) tới
  81,9% (`[2]^5`, hai hạng lớn nhất) — cận dưới `2^ell` chỉ là một phần
  nhỏ của `alpha` trừ khi hạng lớn nhất duy nhất và nhỏ.
- **Biên không trọng số vượt `ell` xa — trọng số là chịu lực.** Số cạnh
  phủ rời down-set trung bình `1,67 ell` (`[2]^4`) tới `2,40 ell`
  (`[2]^5`), cực đại `3 ell` tại `[2]^5`; chỉ 0,08–2,2% down-set có
  biên `<= ell` ở `[4]^3`/`[3]^3`. Bất đẳng thức flux không thể là
  đếm cạnh thuần.
- **Hai flow tự nhiên đều bão hoà flux khắp nơi.** Maximal-chain flow
  và normalized-matching flow (scale `ell`) đều có outflow **đúng bằng
  `ell`** từ mọi down-set không rỗng, không toàn bộ — census kiểm chứng
  `[2]^5`, `[3]^3`; với normalized matching đây là telescoping
  `ell·(|I∩L_r|/|L_r| − |I∩L_{r+1}|/|L_{r+1}|)` cộng dồn theo hạng, với
  chain flow vì mọi maximal chain rời down-set đúng một lần. Vậy "ít
  down-set có outflow nhỏ" là hiển nhiên với hai flow này; nội dung
  thật nằm ở hồ sơ trọng số, và flow của bài báo (outflow biến thiên,
  `<= ell`) phải khác cả hai — cần toàn văn để đối chiếu.
- **Đối xứng hoá mới cho trọng số giữa `O(1/n)`.** Nghiệm vận tải tuỳ ý
  của normalized matching dồn trọng số đúng 1 lên một cạnh giữa ở mọi
  ca kiểm (`[2]^5`, `[3]^3`, `[3]^4`, `[4]^3`). Trung bình hoá theo mọi
  hoán vị tọa độ thì trọng số cạnh giữa lớn nhất `<= 2/n` ở mọi ca
  kiểm, đẳng thức tại `[2]^6` (1/3), `[3]^4` (1/2), `[3]^6` (1/3),
  `[4]^4` (1/2); `[3]^5` là 17/45 < 2/5. Ngược lại maximal-chain flow
  có trọng số giữa > 1 khi `t >= 3, n >= 4` (`[3]^4`: 38/35;
  `[3]^6`: 376/231 ≈ 1,63; `[8]^3`: ≈ 2,12) nên không đạt `O(1/n)`
  theo scale `ell` — chọn flow sai thì mất tính chất trọng số dù flux
  vẫn đúng.
- **Boolean là ca đặc biệt:** tại `[2]^n` (`n = 4, 5, 6` kiểm exact
  từng cạnh) normalized-matching flow đối xứng hoá **bằng đúng**
  maximal-chain flow; chúng tách nhau ngay từ `[3]^3` (trọng số giữa
  7/12 so 14/15).
- **Branching phần tử cực đại rẻ bất ngờ:** `alpha([3]^4)` chỉ 20.847
  trạng thái memo, `alpha([2]^6)` 59.542 trạng thái (0,16 giây);
  nhưng `[2]^7` và `[4]^4` nổ trạng thái trong cap 60–100 giây của
  lab — pivot giữa hạng còn tệ hơn (đã thử, bỏ).

## Chạy

```bash
python3 -m unittest discover -s tests -v   # 18 test
python3 -m benchmarks.bench                # 10 bảng, ~40 giây
```

Thư viện chuẩn thuần, không phụ thuộc ngoài. Mọi số đếm là số nguyên
exact, trọng số flow và trung bình là `Fraction`; tỉ số `log2` chỉ để
hiển thị.

## Cấu trúc

- `antichainflux/core.py` — poset `[t]^n` bitmask, `alpha` exact
  (branching/MacMahon/binomial), census down-set, maximal-chain flow,
  normalized-matching flow (Dinic hữu tỉ tự viết), đối xứng hoá flow.
- `tests/test_antichainflux.py` — 18 test: Dedekind, đối chiếu công
  thức, census, outflow đúng `ell`, throughput từng đỉnh, đẳng thức
  Boolean, cận `2/n`.
- `benchmarks/bench.py` — 10 bảng phát hiện ở trên.

## Hướng tiếp (v0.2)

Đọc toàn văn đối chiếu construction flow gốc (vì sao outflow biến thiên
thay vì hằng `ell`) và định nghĩa flux chính xác; chứng minh cận `2/n`
cho trọng số giữa của normalized-matching flow đối xứng hoá hoặc tìm
phản ví dụ ở `t, n` lớn hơn bằng đối xứng quỹ đạo thay vì `n!` hoán vị;
`alpha([2]^7)`/`alpha([4]^4)` bằng phá đối xứng trạng thái memo;
census hình dạng antichain điển hình khi `t` lớn cố định `n = 3, 4` qua
lấy mẫu down-set đều; supersaturation kiểu Noel–Scott–Sudakov ở cỡ nhỏ.

## Giấy phép

MIT.
