# enjade-lab

Mô hình đồ chơi exact (mọi số là `Fraction`, thư viện chuẩn thuần) về
**chọn chung dịch chuyển vật cứng + biến dạng dưới ràng buộc tiếp
xúc/khớp**: động lực học implicit dự đoán một dịch chuyển cho mỗi vật,
và câu hỏi là *giữ lại bao nhiêu chuyển động dự đoán mà không xuyên
thấu, không kéo giãn khớp quá giới hạn* — so ba cách cắt: truncation
toàn cục (co đều mọi vật), truncation cục bộ (mỗi vật cắt theo hàng
xóm đứng yên), và chọn chung exact.

Lấy cảm hứng từ abstract của *EnJade: Simulating Coupled Multi-Joint
and Deformable Contact Dynamics* (arXiv:2612.36140, nộp 22/12/2026):
truncation toàn cục có thể cần cập nhật liên tiếp để giải nhiều va
chạm, truncation cục bộ có thể triệt tiêu chuyển động khả thi giữa
các vật kề nhau; EnJade giữ chuyển động dự đoán bởi implicit dynamics
và chọn chung dịch chuyển khả thi của vật cứng + biến dạng dưới ràng
buộc tiếp xúc/khớp trong ngân sách tính cố định (abstract không có số
định lượng). Lab này **không tái lập** simulator, nhiệm vụ hay kết quả
của tác giả. Mọi mô hình dưới đây do lab tự định nghĩa tường minh để
đếm được toàn bộ.

## Mô hình

- **Chuỗi 1D**: `n` vật cứng trước một bức tường có đệm biến dạng nén
  tối đa `dmax`. Dự đoán `p[i] >= 0` hướng về tường; lựa chọn `x` kèm
  độ nén đệm `d` khả thi khi `0 <= x[i] <= p[i]`, tiếp xúc
  `x[i] - x[i+1] <= gaps[i]` (vật sau đuổi kịp vật trước), khớp
  `x[i+1] - x[i] <= joints[i]` (giới hạn kéo giãn), tường
  `x[n-1] - d <= wall_gap`, `0 <= d <= dmax`.
- **Chọn chung (joint selection)**: phần tử lớn nhất theo từng toạ độ
  của miền khả thi, tìm bằng lan truyền ràng buộc exact.
- **Truncation toàn cục**: co đều `x = alpha * p`, một lần (alpha là
  tỉ lệ chặt nhất) hoặc liên tiếp từng va chạm một.
- **Truncation cục bộ**: mỗi vật cắt theo hàng xóm đứng yên, hoặc theo
  dự đoán của hàng xóm (local-pred).
- **Đánh đổi thật**: phạt nén đệm `lambda * d`, ngân sách tổng dịch
  chuyển, trọng số âm — giải LP exact bằng liệt kê đỉnh.
- **Census**: mọi hồ sơ dự đoán `p_i in {0,1,2,3}` (63 hồ sơ, `n=3`),
  sai số ước lượng khe hở và biên an toàn.

## Phát hiện chính

1. **Chọn chung không có đánh đổi khi mọi trọng số dương.** Miền khả
   thi đóng dưới phép max từng toạ độ, nên tồn tại một lựa chọn lớn
   nhất đồng thời tối ưu cho *mọi* vector trọng số dương — kiểm chứng
   bằng LP exact trên census trọng số/hồ sơ. Đánh đổi chỉ xuất hiện
   khi có phạt đệm, ngân sách tổng, hoặc trọng số âm (mục 6). Đây là
   lý do "chọn chung" rẻ: nó là điểm cố định lớn nhất, không phải bài
   toán tối ưu hoá thật sự.
2. **Truncation cục bộ triệt tiêu chuyển động theo `1/n`.** Chuỗi chạm
   nhau, đệm đủ cho mọi vật đi hết dự đoán: chọn chung giữ 100% mọi
   `n`, truncation cục bộ chỉ giữ vật cuối — 50/33,33/25/20/12,50% ở
   `n = 2/3/4/5/8`. Census 63 hồ sơ: cục bộ giữ 65,55% so chọn chung
   82,31% (khe hở 1), và 18,40% so 37,56% khi chạm nhau. Cắt theo dự
   đoán hàng xóm (local-pred) giữ *nhiều hơn* chọn chung (51,41% so
   37,56% khi chạm nhau) nhưng mua bằng xuyên thấu: 29/63 hồ sơ xuyên,
   xuyên trung bình 0,6349. Không có truncation cục bộ nào vừa an toàn
   vừa không triệt tiêu.
3. **Truncation toàn cục thua vì co đều, không phải vì liên tiếp.**
   Census: toàn cục giữ 71,96% so chọn chung 82,31% (khe hở 1),
   14,81% so 37,56% (chạm nhau), 22,75% so 50,53% (khớp cứng);
   chọn chung thắng toàn cục ở 32–48/63 hồ sơ tuỳ chế độ. Nhưng
   truncation liên tiếp từng va chạm cho *đúng* kết quả một-lần ở
   63/63 hồ sơ mọi chế độ — co đều là phép đồng nhất theo tỉ lệ chặt
   nhất, thứ tự giải va chạm chỉ đổi số vòng (tới `n-1` vòng ở hồ sơ
   dựng sẵn tỉ lệ giảm dần), không đổi chuyển động giữ lại. Chi phí
   của toàn cục là chuyển động, chi phí của liên tiếp chỉ là vòng lặp.
4. **Đệm biến dạng là van xả duy nhất của chuỗi chạm nhau, và giá trị
   của nó là số vật nó kéo theo.** Chuỗi chạm nhau không đệm: mọi
   chính sách giữ 0%. Census theo `dmax = 0, 1/2, 1, 2, 4`: chọn chung
   giữ 0/18,78/37,56/53,71/59,34%, toàn cục chỉ 0/7,41/14,81/24,87/
   30,16% — đệm càng lớn khoảng cách chọn-chung/toàn-cục càng rộng
   tuyệt đối. Phạt nén đệm có ngưỡng vách đá: khe hở 0, `p=(3,3,3)`,
   đệm dùng hết tới `lambda = 5/2` rồi sụp về 0 ở `lambda = 3` — đúng
   số vật chuyển động cùng nhau nhờ đệm. Có khe hở 1, ngưỡng mềm thành
   bậc thang `d = 2 -> 1 -> 0` tại `lambda = 5/2` và `4`, vì vật phía
   sau còn khe hở để đi mà không cần đệm.
5. **Giới hạn khớp là ràng buộc ẩn quyết định phần lớn chuyển động.**
   Census khe hở 1: giới hạn khớp `0, 1/2, 1, 2, 10` cho giữ lại trung
   bình 50,53/64,40/75,47/81,73/82,31%; khớp chạm giới hạn ở 55/63 hồ
   sơ khi cứng, 38/63 ở giới hạn `1/2` và `1`. Nới khớp từ 2 lên vô
   hạn chỉ mua 0,58 điểm — qua một ngưỡng, tiếp xúc mới là ràng buộc
   chính (chạm 48/63 hồ sơ). Mô phỏng chỉ kiểm tra tiếp xúc mà bỏ khớp
   sẽ báo chuyển động khả thi cao hơn thật tới ~32 điểm ở khớp cứng.
6. **Ngân sách tổng biến chọn chung thành bài toán phân bổ, và co đều
   không phân bổ được.** Ngân sách tổng dịch chuyển `B`, trọng số đầu
   mút `(1,1,5)`: LP exact thắng toàn-cục-co-theo-ngân-sách 16/3 đơn
   vị mục tiêu ở `B=2` (10 so 14/3), 4 ở `B=3` (11 so 7), vẫn 4/3 ở
   `B=5`; trọng số đều thì gain đúng 0 mọi `B` — ngân sách chỉ đau khi
   các vật không ngang giá. Trọng số âm phá hẳn phần tử lớn nhất:
   `w=(1,-2,1)` (vật giữa phải đứng yên) LP cho `(1,0,1)` mục tiêu 2,
   phần tử lớn nhất `(3,3,2)` mục tiêu -1.
7. **Ngân sách tính cố định: lan truyền rẻ, liệt kê nổ.** Chọn chung
   bằng lan truyền Jacobi cần tối đa `n+1` vòng (chuỗi chạm nhau),
   census nhị phân `n=5` trung bình 2,84 vòng; quét luân phiên
   ngược/xuôi tối đa 4 lượt quét ở `n=3..5` census. Ngược lại liệt kê
   đỉnh LP ngây thơ cần 715 ứng viên ở `n=3`, 54.264 ở `n=5`,
   38.567.100 ở `n=8`, và census lưới `5^(n+1)` cũng nổ tương tự.
   "Ngân sách cố định mỗi bước" khả thi chính vì cấu trúc lưới
   (lattice) của miền khả thi, không phải vì tối ưu hoá nhanh.
8. **Ước lượng khe hở sai là xuyên thấu chắc chắn, biên an toàn mua
   bằng chuyển động.** Khe hở thật 0 nhưng ước lượng thừa `1/4, 1/2, 1`:
   xuyên thấu ở 63/63 hồ sơ mọi mức thừa, xuyên trung bình
   0,4881/0,9444/1,6508 — chọn chung tin tuyệt đối vào khe hở được cấp.
   Biên an toàn `s` trừ vào khe hở danh định 1 (khe thật thuộc
   `{1/2, 1, 3/2}`): `s=1/4` giảm xuyên trung bình một nửa
   (0,2821 -> 0,1410) nhưng tỉ lệ hồ sơ xuyên không đổi 48,15%;
   `s=1/2` xoá xuyên hoàn toàn (0/702) với giá giữ lại 65,10% ->
   46,63%; `s=3/4` không an toàn hơn mà giữ lại còn 34,68%. Biên đúng
   bằng sai số tối đa là biên tối ưu; thừa biên chỉ đốt chuyển động.

## Chạy

```bash
python3 -m unittest discover -s tests -v   # 26 test
python3 -m benchmarks.bench                # 8 bảng exact
```

Thư viện chuẩn thuần, không phụ thuộc ngoài.

## English summary

Exact toy models (all numbers are `Fraction`, standard library only) of
joint rigid/deformable displacement selection under contact and joint
constraints, inspired only by the EnJade abstract (arXiv:2612.36140)
without reproducing its simulator or results. A 1-D chain of rigid
bodies faces a wall with a deformable pad; implicit dynamics predicts
displacements and a selection must respect contact gaps, joint stretch
limits and pad capacity. Findings: with positive weights joint
selection has no trade-off at all — the feasible region is a lattice
with a greatest element optimal for every weight vector, found by
constraint propagation in at most n+1 rounds. Local truncation against
frozen neighbours suppresses motion like 1/n in chain length, while
truncating against neighbours' predictions retains more than the
optimum only by penetrating (29/63 census profiles). Global uniform
scaling loses 10–28 points of retained motion against joint selection,
but successive per-impact global truncation retains exactly the same
motion as one-shot scaling — order costs rounds, not motion. The pad
is the only vent for a touching chain and its penalty threshold equals
the number of bodies it drags along; joint stretch limits bind in most
census profiles and ignoring them overstates feasible motion by up to
~32 points. A total-displacement budget turns selection into real
allocation where uniform scaling cannot reallocate, and negative
weights break the greatest element entirely. Overestimating gaps
penetrates in every census profile; a safety margin equal to the
worst-case gap error removes penetration at a steep retained-motion
price, and any larger margin only burns motion.

## Giấy phép

MIT — xem `LICENSE`.
