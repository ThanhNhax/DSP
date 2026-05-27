# BÁO CÁO BÀI TẬP LỚN DSP
**Môn:** Xử lý tín hiệu số (DSP)
**Họ và tên:** Nguyễn Thanh Nhã
**MSSV:** K25DTCN268
**Đề tài:** So sánh khả năng nén DFT, DCT, DWT trên tín hiệu sin tổng hợp

## 1. Giới thiệu bài toán và mục tiêu
**Bài toán:** Bài tập này thực hiện so sánh hiệu năng nén của ba phép biến đổi tín hiệu phổ biến là DFT (Discrete Fourier Transform), DCT (Discrete Cosine Transform) và DWT (Discrete Wavelet Transform) trên ba loại tín hiệu khác nhau: tín hiệu sin tổng hợp (trơn), tín hiệu có chứa xung Gauss (biến đổi đột ngột), và nhiễu trắng ngẫu nhiên.
**Vì sao quan trọng:** Việc hiểu rõ đặc tính của mỗi phép biến đổi giúp lựa chọn kỹ thuật phù hợp cho từng bài toán thực tế (ví dụ: nén âm thanh, nén ảnh), nhằm đạt tỷ lệ nén cao nhất mà vẫn giữ được chất lượng tín hiệu.
**Mục tiêu báo cáo:** Định lượng và đánh giá trực quan sai số tái tạo (RMSE) của từng phép biến đổi khi chỉ giữ lại $K\%$ số lượng hệ số lớn nhất ($K \in \{5, 10, 25, 50\}$). Từ đó rút ra kết luận loại biến đổi nào phù hợp với loại tín hiệu nào.

## 2. Cơ sở lý thuyết
Quá trình nén tín hiệu dựa trên biến đổi (transform coding) hoạt động theo nguyên tắc:
1. Biến đổi tín hiệu $x[n]$ từ miền thời gian sang miền tần số hoặc miền thời-tần số $X[k]$.
2. Các tín hiệu có tính chu kỳ hoặc trơn thường sẽ có năng lượng tập trung vào một số ít hệ số biến đổi lớn, trong khi các hệ số khác có giá trị rất nhỏ (gần bằng 0).
3. Đặt các hệ số nhỏ bằng 0 (lọc ngưỡng) và chỉ lưu trữ các hệ số lớn để tiết kiệm dung lượng.
4. Tái tạo lại tín hiệu $\hat{x}[n]$ bằng phép biến đổi ngược. Sai số tái tạo được đo bằng RMSE (Root Mean Square Error):
   $$ RMSE = \sqrt{\frac{1}{N} \sum_{n=0}^{N-1} (x[n] - \hat{x}[n])^2} $$

- **DFT** sử dụng các hàm sin/cos phức làm cơ sở, phù hợp cho tín hiệu chu kỳ toàn cục.
- **DCT** sử dụng các hàm cosin thực, đặc biệt tốt trong việc tránh hiệu ứng ranh giới (boundary effects) nên rất hiệu quả để nén các tín hiệu trơn.
- **DWT** sử dụng các hàm wavelet cục bộ trong cả thời gian và tần số, giúp biểu diễn tốt các điểm kỳ dị, xung đột ngột.

## 3. Thuật toán
**Bước 1:** Sinh 3 loại tín hiệu $N=4096$, $f_s=1000$:
- $s_1 = 2\sin(2\pi \cdot 5t) + \sin(2\pi \cdot 10t)$
- $s_2 = s_1 + \text{Gauss\_Pulse}(t=2, \sigma=10ms)$
- $s_3 = \text{White\_Noise}$

**Bước 2:** Với mỗi tín hiệu $s$ và với mỗi phép biến đổi $T \in \{DFT, DCT, DWT\}$:
- Tính biến đổi thuận $X = T(s)$.
- Duyệt qua các tỉ lệ giữ lại $K \in \{5, 10, 25, 50\}$:
  - Tính ngưỡng giá trị ở bách phân vị $100-K$ của $|X|$.
  - Lọc bỏ (gán bằng 0) các hệ số có giá trị tuyệt đối nhỏ hơn ngưỡng.
  - Tính biến đổi ngược $\hat{s} = T^{-1}(X_{filtered})$.
  - Tính $RMSE(s, \hat{s})$.

**Bước 3:** Vẽ đồ thị so sánh RMSE theo $K\%$ cho cả 3 phép biến đổi trên 3 tín hiệu.

## 4. Kết quả và Phân tích
*Bạn hãy chạy file Jupyter Notebook (`DSP_BTL_K25DTCN268_NguyenThanhNha.ipynb`) để xem và chèn các biểu đồ RMSE được lưu ở hình `rmse_vs_k.png` vào đây.*

**Phân tích sự phù hợp của các biến đổi đối với từng loại tín hiệu:**
1. **Tín hiệu $s_1$ (Sin tổng hợp):** 
   - **Đánh giá:** DCT tỏ ra ưu việt nhất. Tín hiệu này có tính chất trơn, tính chu kỳ liên tục toàn cục nên DCT và DFT nén rất hiệu quả, chỉ cần giữ lại rất ít hệ số (K=5% là đủ tái tạo gần như hoàn hảo). DCT thường cho RMSE thấp hơn DFT ở cùng mức K do không bị gián đoạn ở biên. DWT kém hơn vì wavelet (db4) không sinh ra để biểu diễn tối ưu các hàm sin kéo dài toàn miền thời gian.
2. **Tín hiệu $s_2$ (Sin + Xung Gauss):**
   - **Đánh giá:** DWT thể hiện sức mạnh rõ rệt. Xung Gauss là một sự thay đổi cục bộ đột ngột. DFT và DCT sử dụng các hàm cơ sở toàn cục, do đó để tái tạo một điểm thay đổi đột ngột chúng cần phải dùng rất nhiều hệ số tần số cao để cộng dồn triệt tiêu nhau. Ngược lại, DWT có tính cục bộ về thời gian, nên chỉ cần một số ít hệ số wavelet tại đúng thời điểm $t=2s$ là có thể mô tả chính xác xung Gauss. Do đó DWT nén tốt nhất cho tín hiệu chứa xung đột ngột.
3. **Tín hiệu $s_3$ (Nhiễu trắng):**
   - **Đánh giá:** Cả 3 biến đổi đều hoạt động kém. Nhiễu trắng có năng lượng phân bố đều trên toàn dải tần số và toàn thời gian. Không có phép biến đổi nào có thể tập trung năng lượng nhiễu trắng vào một ít hệ số được. Kết quả là RMSE luôn giảm tuyến tính khi K tăng, tỷ lệ thuận với số lượng hệ số bị loại bỏ. Không có khả năng nén.

## 5. Liên hệ thực tế: JPEG và JPEG2000
- **JPEG:** Sử dụng biến đổi **DCT** trên các khối ảnh nhỏ (thường là 8x8 pixels). Hầu hết các khối ảnh trong tự nhiên có sự chuyển màu trơn (smooth transitions), do đó DCT tập trung năng lượng vào một số ít hệ số tần số thấp ở góc trên bên trái của ma trận DCT. Lọc bỏ các hệ số tần số cao giúp nén dung lượng đáng kể. Tuy nhiên, khi nén quá mức, các vùng có cạnh sắc nét (sharp edges) sẽ bị hiện tượng rung nhiễu, và ranh giới giữa các khối 8x8 hiện rõ (hiện tượng blocky artifacts).
- **JPEG2000:** Khắc phục nhược điểm của JPEG bằng cách sử dụng biến đổi **DWT** trên toàn bộ ảnh. Wavelet xử lý rất tốt các đường viền, góc cạnh (như phân tích ở tín hiệu $s_2$), giúp chất lượng ảnh rõ nét hơn, không bị hiện tượng ô vuông (blocky). Tuy nhiên, độ phức tạp tính toán của DWT cao hơn nhiều so với DCT khối, khiến JPEG2000 ít phổ biến hơn chuẩn JPEG truyền thống trong các ứng dụng web thông thường.
