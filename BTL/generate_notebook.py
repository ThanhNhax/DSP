import json

notebook_content = {
    "cells": [
        {
            "cell_type": "markdown",
            "metadata": {},
            "source": [
                "# Bài Tập Lớn DSP\n",
                "**Đề tài:** So sánh khả năng nén DFT, DCT, DWT trên tín hiệu sin tổng hợp\n",
                "**Họ và tên:** Nguyễn Thanh Nhã\n",
                "**MSSV:** K25DTCN268"
            ]
        },
        {
            "cell_type": "markdown",
            "metadata": {},
            "source": [
                "## 1. Import Thư Viện"
            ]
        },
        {
            "cell_type": "code",
            "execution_count": None,
            "metadata": {},
            "outputs": [],
            "source": [
                "import numpy as np\n",
                "import matplotlib.pyplot as plt\n",
                "import scipy.fftpack as sfft\n",
                "import scipy.fft as sfft_new\n",
                "import pywt\n",
                "\n",
                "# Cấu hình hình vẽ\n",
                "plt.rcParams['figure.figsize'] = (12, 6)\n",
                "plt.rcParams['font.size'] = 11\n",
                "plt.rcParams['axes.grid'] = True"
            ]
        },
        {
            "cell_type": "markdown",
            "metadata": {},
            "source": [
                "## 2. Sinh Dữ Liệu Tín Hiệu\n",
                "Sinh 3 loại tín hiệu test với $f_s=1000$ Hz, $N=4096$ mẫu."
            ]
        },
        {
            "cell_type": "code",
            "execution_count": None,
            "metadata": {},
            "outputs": [],
            "source": [
                "fs = 1000\n",
                "N = 4096\n",
                "t = np.arange(N) / fs\n",
                "\n",
                "# s1: Sin tổng hợp\n",
                "s1 = 2 * np.sin(2 * np.pi * 5 * t) + np.sin(2 * np.pi * 10 * t)\n",
                "\n",
                "# s2: Sin tổng hợp + Xung Gauss tại t=2s, sigma=10ms\n",
                "sigma = 10e-3 # 10ms\n",
                "t0 = 2.0\n",
                "gauss_pulse = np.exp(-0.5 * ((t - t0) / sigma) ** 2)\n",
                "s2 = s1 + 5 * gauss_pulse # Nhân biên độ 5 để xung rõ hơn\n",
                "\n",
                "# s3: Nhiễu trắng\n",
                "np.random.seed(42)\n",
                "s3 = np.random.randn(N)\n",
                "\n",
                "signals = {'s1 (Sin tổng hợp)': s1, 's2 (Sin + Xung Gauss)': s2, 's3 (Nhiễu trắng)': s3}\n",
                "\n",
                "fig, axes = plt.subplots(3, 1, figsize=(12, 10), sharex=True)\n",
                "for ax, (name, sig) in zip(axes, signals.items()):\n",
                "    ax.plot(t, sig)\n",
                "    ax.set_title(name)\n",
                "    ax.set_ylabel('Biên độ')\n",
                "axes[-1].set_xlabel('Thời gian (s)')\n",
                "plt.tight_layout()\n",
                "plt.savefig('signals.png', dpi=150, bbox_inches='tight')\n",
                "plt.show()"
            ]
        },
        {
            "cell_type": "markdown",
            "metadata": {},
            "source": [
                "## 3. Các Phép Biến Đổi và Hàm Nén\n",
                "Chúng ta định nghĩa hàm để thực hiện nén (chỉ giữ lại $K\\%$ hệ số lớn nhất) và tái tạo tín hiệu, sau đó tính RMSE."
            ]
        },
        {
            "cell_type": "code",
            "execution_count": None,
            "metadata": {},
            "outputs": [],
            "source": [
                "def compress_and_reconstruct_dft(signal, K_ratio):\n",
                "    X = sfft.fft(signal)\n",
                "    # Tìm ngưỡng\n",
                "    threshold = np.percentile(np.abs(X), 100 - K_ratio)\n",
                "    X_thresh = np.where(np.abs(X) >= threshold, X, 0)\n",
                "    signal_rec = np.real(sfft.ifft(X_thresh))\n",
                "    return signal_rec\n",
                "\n",
                "def compress_and_reconstruct_dct(signal, K_ratio):\n",
                "    X = sfft_new.dct(signal, norm='ortho')\n",
                "    threshold = np.percentile(np.abs(X), 100 - K_ratio)\n",
                "    X_thresh = np.where(np.abs(X) >= threshold, X, 0)\n",
                "    signal_rec = sfft_new.idct(X_thresh, norm='ortho')\n",
                "    return signal_rec\n",
                "\n",
                "def compress_and_reconstruct_dwt(signal, K_ratio):\n",
                "    coeffs = pywt.wavedec(signal, 'db4')\n",
                "    # Trải phẳng tất cả hệ số để tìm ngưỡng\n",
                "    coeffs_flat, coeff_slices = pywt.coeffs_to_array(coeffs)\n",
                "    threshold = np.percentile(np.abs(coeffs_flat), 100 - K_ratio)\n",
                "    \n",
                "    # Cắt hệ số nhỏ\n",
                "    coeffs_thresh = [np.where(np.abs(c) >= threshold, c, 0) for c in coeffs]\n",
                "    signal_rec = pywt.waverec(coeffs_thresh, 'db4')\n",
                "    # Kích thước có thể lệch một chút do pad, nên cắt về kích thước gốc\n",
                "    return signal_rec[:len(signal)]\n",
                "\n",
                "def calc_rmse(original, reconstructed):\n",
                "    return np.sqrt(np.mean((original - reconstructed) ** 2))"
            ]
        },
        {
            "cell_type": "markdown",
            "metadata": {},
            "source": [
                "## 4. Tính Toán RMSE theo K% cho từng biến đổi"
            ]
        },
        {
            "cell_type": "code",
            "execution_count": None,
            "metadata": {},
            "outputs": [],
            "source": [
                "K_ratios = [5, 10, 25, 50]\n",
                "results = {}\n",
                "\n",
                "for sig_name, sig_data in signals.items():\n",
                "    res_dft = []\n",
                "    res_dct = []\n",
                "    res_dwt = []\n",
                "    \n",
                "    for K in K_ratios:\n",
                "        # DFT\n",
                "        rec_dft = compress_and_reconstruct_dft(sig_data, K)\n",
                "        res_dft.append(calc_rmse(sig_data, rec_dft))\n",
                "        \n",
                "        # DCT\n",
                "        rec_dct = compress_and_reconstruct_dct(sig_data, K)\n",
                "        res_dct.append(calc_rmse(sig_data, rec_dct))\n",
                "        \n",
                "        # DWT\n",
                "        rec_dwt = compress_and_reconstruct_dwt(sig_data, K)\n",
                "        res_dwt.append(calc_rmse(sig_data, rec_dwt))\n",
                "        \n",
                "    results[sig_name] = {'DFT': res_dft, 'DCT': res_dct, 'DWT': res_dwt}"
            ]
        },
        {
            "cell_type": "markdown",
            "metadata": {},
            "source": [
                "## 5. Vẽ Đồ Thị So Sánh"
            ]
        },
        {
            "cell_type": "code",
            "execution_count": None,
            "metadata": {},
            "outputs": [],
            "source": [
                "fig, axes = plt.subplots(1, 3, figsize=(18, 5))\n",
                "\n",
                "for ax, (sig_name, sig_res) in zip(axes, results.items()):\n",
                "    ax.plot(K_ratios, sig_res['DFT'], marker='o', label='DFT')\n",
                "    ax.plot(K_ratios, sig_res['DCT'], marker='s', label='DCT')\n",
                "    ax.plot(K_ratios, sig_res['DWT'], marker='^', label='DWT')\n",
                "    ax.set_title(f'RMSE vs K% trên {sig_name}')\n",
                "    ax.set_xlabel('Hệ số giữ lại K (%)')\n",
                "    ax.set_ylabel('RMSE')\n",
                "    ax.legend()\n",
                "    ax.grid(True)\n",
                "\n",
                "plt.tight_layout()\n",
                "plt.savefig('rmse_vs_k.png', dpi=150, bbox_inches='tight')\n",
                "plt.show()"
            ]
        }
    ],
    "metadata": {
        "kernelspec": {
            "display_name": "Python 3",
            "language": "python",
            "name": "python3"
        },
        "language_info": {
            "codemirror_mode": {
                "name": "ipython",
                "version": 3
            },
            "file_extension": ".py",
            "mimetype": "text/x-python",
            "name": "python",
            "nbconvert_exporter": "python",
            "pygments_lexer": "ipython3",
            "version": "3.8.10"
        }
    },
    "nbformat": 4,
    "nbformat_minor": 4
}

with open(r'c:\Users\PC\OneDrive\Documents\Đại học\DSP\BTL\DSP_BTL_K25DTCN268_NguyenThanhNha.ipynb', 'w', encoding='utf-8') as f:
    json.dump(notebook_content, f, ensure_ascii=False, indent=2)
