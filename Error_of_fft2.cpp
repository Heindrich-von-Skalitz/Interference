#include"MyMath.h"
#include<chrono>
#include <random>

int main()
{
    std::random_device rd;
    std::mt19937 gen(rd());
    std::uniform_real_distribution<double> dis(-10.0, 10.0); // 范围 [-10, 10)

    complex a(1, -3);
    std::cout << a.pow(3) << std::endl;
    std::vector<std::vector<complex>> c, b, d;
    double tmp;
    for (int j = 2; j <= 8192; j *= 2) {
        // 调整数组大小并保持原有数据（新增元素使用默认complex(1,0)）
        c.resize(j);
        for (int i = 0; i < c.size(); i++) {
            c[i].resize(j);
            for (int k = 0; k < c.size(); k++){
                c[i][k].re = dis(gen);
                c[i][k].im = dis(gen);
        }
        }

        // FFT前计时
        auto start = std::chrono::high_resolution_clock::now();

        // 执行FFT
        b = ifft2(fft2(c));
        tmp = 0;
        for (int i = 0; i < c.size(); i++) {
            for (int k = 0; k < c.size(); k++) {
                tmp += (b[i][k] - c[i][k]).abs()/sqrt(b[i][k].abs()* b[i][k].abs()+ c[i][k].abs() * c[i][k].abs());
            }
        }

        // FFT后计时
        auto end = std::chrono::high_resolution_clock::now();

        // 计算时间差
        auto duration = std::chrono::duration_cast<std::chrono::microseconds>(end - start);

        // 输出结果
        std::cout << j << " " << tmp << std::endl;
    }
}