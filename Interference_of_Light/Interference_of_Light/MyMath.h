#pragma once
#include<iostream>
#include<math.h>
#include<vector>
#include<limits>
#include<omp.h>
#include <immintrin.h>

inline void sincos(double angle, double* s, double* c) {
    __m128d x = _mm_load_sd(&angle);
    __m128d s_val, c_val;
    s_val = _mm_sin_pd(x);
    c_val = _mm_cos_pd(x);
    _mm_store_sd(s, s_val);
    _mm_store_sd(c, c_val);
}

#define pi 3.1415926

class complex {
public:
    double re, im;
    complex() { re = 1, im = 0; }
    complex(double new1_, double new2_) { re = new1_, im = new2_; }
    complex(double new_) { re = new_, im = 0; }
    complex operator+(const complex& inp)const;
    complex operator-(const complex& inp)const;
    complex operator*(const complex& inp)const;
    complex operator/(const complex& inp)const;
    complex operator*(const double& inp)const;
    complex operator/(const double& inp)const;
    complex conj() const;
    double abs() const;
    double phase() const;
    friend std::ostream& operator<<(std::ostream& oper, const complex& inp) { oper << inp.re; if (inp.im >= 0) { oper << " + " << inp.im << " i"; } else { { oper << " - " << -inp.im << " i"; } } return oper; }
    complex pow(int inp)const;
    friend complex exp(const complex& inp);
};

complex complex::operator+(const complex& inp) const {
    return complex(re + inp.re, im + inp.im);
}

complex complex::operator-(const complex& inp) const {
    return complex(re - inp.re, im - inp.im);
}

complex complex::operator*(const complex& inp) const {
    return complex(re * inp.re - im * inp.im, im * inp.re + re * inp.im);
}

complex complex::operator/(const complex& inp) const {
    return complex((re * inp.re + im * inp.im) / inp.abs(), (im * inp.re - re * inp.im) / inp.abs());
}

complex complex::operator*(const double& inp) const {
    return complex(re * inp, im * inp);
}

complex complex::operator/(const double& inp) const {
    return complex(re / inp, im / inp);
}

complex complex::conj()const {
    return complex(re, -im);
}

double complex::abs()const {
    return sqrt(re * re + im * im);
}

double complex::phase()const {
    if (re == 0 && im == 0) {
        return std::numeric_limits<double>::quiet_NaN();
    }
    return std::atan2(im, re);
}

complex complex::pow(int inp) const {
    double ph = phase() * inp;
    return complex(std::cos(ph), std::sin(ph)) * std::pow(sqrt(re * re + im * im), inp);
}

complex exp(const complex& inp) {
    return complex(std::cos(inp.im), std::sin(inp.im))* std::exp(inp.re);
}

void bit_reverse_permutation(std::vector<complex>& data) {
    int n = data.size();
    for (int i = 1, j = 0; i < n; ++i) {
        int mask = n >> 1;
        while (j & mask) {
            j ^= mask;
            mask >>= 1;
        }
        j ^= mask;
        if (i < j) std::swap(data[i], data[j]);
    }
}

std::vector<complex> fft(std::vector<complex> input) {
    int n = input.size();
    bit_reverse_permutation(input);

    // 预计算所有可能的旋转因子
    std::vector<std::vector<complex>> twiddle_factors;
    for (int s = 1; (1 << s) <= n; ++s) {
        int m = 1 << s;
        double angle = -2 * pi / m;
        std::vector<complex> factors(m / 2);

        // 使用sincos优化角度计算
        for (int j = 0; j < m / 2; ++j) {
            double c, s;
            sincos(angle * j, &s, &c);
            factors[j] = { c, s };
        }
        twiddle_factors.push_back(factors);
    }

    // 蝶形运算优化
    for (int s = 1; (1 << s) <= n; ++s) {
        int m = 1 << s;
        int mh = m >> 1;
        auto& factors = twiddle_factors[s - 1];

#pragma omp parallel for schedule(guided)
        for (int k = 0; k < n; k += m) {
#pragma omp simd
            for (int j = 0; j < mh; ++j) {
                complex w = factors[j];
                int idx1 = k + j;
                int idx2 = idx1 + mh;
                complex u = input[idx1];
                complex t = w * input[idx2];
                input[idx1] = u + t;
                input[idx2] = u - t;
            }
        }
    }
    return input;
}

// 矩阵转置优化缓存访问
template<typename T>
std::vector<std::vector<T>> transpose(const std::vector<std::vector<T>>& mat) {
    size_t rows = mat.size(), cols = mat[0].size();
    std::vector<std::vector<T>> res(cols, std::vector<T>(rows));
#pragma omp parallel for collapse(2)
    for (size_t i = 0; i < rows; ++i)
        for (size_t j = 0; j < cols; ++j)
            res[j][i] = mat[i][j];
    return res;
}

std::vector<std::vector<complex>> fft2(std::vector<std::vector<complex>> input) {
    // 行变换
#pragma omp parallel for
    for (auto& row : input) row = fft(row);

    // 转置优化列访问
    auto transposed = transpose(input);

    // 列变换
#pragma omp parallel for
    for (auto& row : transposed) row = fft(row);

    return transpose(transposed);
}

std::vector<complex> ifft(std::vector<complex> input) {
    const int n = input.size();
    if ((n & (n - 1)) != 0) {
        throw std::invalid_argument("IFFT输入长度必须是2的幂");
    }

    // 第一阶段：共轭变换（并行优化）
#pragma omp parallel for simd aligned(input:64)
    for (int i = 0; i < n; ++i) {
        input[i] = input[i].conj();
    }

    // 第二阶段：复用FFT算法（保留并行逻辑）
    auto result = fft(std::move(input));

    // 第三阶段：二次共轭与归一化（向量化优化）
    const double scale = 1.0 / n;
#pragma omp parallel for simd aligned(result:64)
    for (int i = 0; i < n; ++i) {
        result[i] = result[i].conj() * scale;
    }

    return result;
}

std::vector<std::vector<complex>> ifft2(std::vector<std::vector<complex>> input) {
    // 输入校验
    if (input.empty() || input[0].empty()) {
        throw std::invalid_argument("输入矩阵不能为空");
    }
    const int rows = input.size();
    const int cols = input[0].size();
    if ((rows & (rows - 1)) != 0 || (cols & (cols - 1)) != 0) {
        throw std::invalid_argument("矩阵维度必须是2的幂");
    }

    // 第一阶段：行方向IFFT（NUMA优化）
#pragma omp parallel for schedule(guided) num_threads(omp_get_max_threads()/2)
    for (auto& row : input) {
        row = ifft(std::move(row));
    }

    // 第二阶段：矩阵转置（缓存优化）
    auto transposed = transpose(input);

    // 第三阶段：列方向IFFT（负载均衡优化）
#pragma omp parallel for schedule(dynamic) num_threads(omp_get_max_threads()/2)
    for (auto& row : transposed) {
        row = ifft(std::move(row));
    }

    // 第四阶段：最终转置（分块转置优化）
    constexpr int cache_block = 64; // 匹配L1缓存行
    std::vector<std::vector<complex>> result(rows, std::vector<complex>(cols));
#pragma omp parallel for collapse(2) schedule(static) 
    for (int i = 0; i < rows; i += cache_block) {
        for (int j = 0; j < cols; j += cache_block) {
            for (int bi = i; bi < std::min(i + cache_block, rows); ++bi) {
                for (int bj = j; bj < std::min(j + cache_block, cols); ++bj) {
                    result[bi][bj] = transposed[bj][bi];
                }
            }
        }
    }

    return result;
}

std::vector<std::vector<complex>> dot_product(const std::vector<std::vector<complex>>& inp1_, const std::vector<std::vector<complex>>& inp2_)
{
    // 维度校验阶段
    if (inp1_.size() != inp2_.size()) return {};
    for (size_t i = 0; i < inp1_.size(); ++i) {
        if (inp1_[i].size() != inp2_[i].size()) {
            return {};
        }
    }

    // 预分配结果内存
    std::vector<std::vector<complex>> result(inp1_.size());

#pragma omp parallel for schedule(dynamic)
    for (size_t i = 0; i < inp1_.size(); ++i) {
        const auto& row1 = inp1_[i];  // 避免多次解引用
        const auto& row2 = inp2_[i];
        std::vector<complex> tmp(row1.size());

        // SIMD 优化元素级操作
#pragma omp simd
        for (size_t j = 0; j < row1.size(); ++j) {
            tmp[j] = row1[j] * row2[j];
        }

        result[i] = move(tmp);  // 移动语义减少拷贝
    }
    return result;
}

// 一维向量外积 (生成矩阵)
std::vector<std::vector<complex>> dot_product(
    const std::vector<complex>& inp1_,
    const std::vector<complex>& inp2_)
{
    const size_t m = inp1_.size();
    const size_t n = inp2_.size();
    std::vector<std::vector<complex>> result(m);

    // 动态调度应对可能的不均匀计算
#pragma omp parallel for schedule(dynamic)
    for (size_t i = 0; i < m; ++i) {
        std::vector<complex> row(n);
        const auto& elem = inp1_[i];  // 缓存当前元素

#pragma omp simd
        for (size_t j = 0; j < n; ++j) {
            row[j] = elem * inp2_[j];
        }

        result[i] = move(row);
    }
    return result;
}

std::vector<complex> fftshift(std::vector<complex> inp_) {
    std::vector<complex> out(inp_.size());
    int size_ = inp_.size() / 2;
    for (int i = 0; i < size_; i++) {
        out[i] = inp_[i + size_];
        out[i + size_] = inp_[i];
    }
    return out;
}

std::vector<complex> operator*(std::vector<complex> inp1, std::vector<complex> inp2) {
    std::vector<complex> out(inp1.size());
    for (int i = 0; i < inp1.size(); i++) {
        out[i] = inp1[i] * inp2[i];
    }
    return out;
}