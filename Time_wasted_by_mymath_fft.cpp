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
    std::vector<complex> c, b, d;
    double tmp;
    c.resize(8192);
    for (int j = 2; j <= 134217728; j *= 2) {
        // 调整数组大小并保持原有数据（新增元素使用默认complex(1,0)）
        c.resize(j);
        for (int i = 0; i < c.size(); i++) {
            c[i].re = dis(gen);
            c[i].im = dis(gen);
        }

        // FFT前计时
        auto start = std::chrono::high_resolution_clock::now();

        // 执行FFT
        fft(c);

        // FFT后计时
        auto end = std::chrono::high_resolution_clock::now();

        // 计算时间差
        auto duration = std::chrono::duration_cast<std::chrono::microseconds>(end - start);

        // 输出结果
        std::cout << j << " " << duration.count() << std::endl;
    }
}